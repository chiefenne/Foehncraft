//! Flamelet tables (stage H2, SF13 brought forward; D360, D364, D365):
//! flamelet-generated manifolds of premixed flames (FGM; van Oijen & de
//! Goey 2000, Combust. Sci. Technol. 161:113) and flamelet/progress-
//! variable tables of diffusion flames (FPV; Pierce & Moin 2004, J. Fluid
//! Mech. 504:73), built from the flamelets of [`super::flamelet`] with
//! mixture-averaged diffusion, hydrogen first (D364), stored dense (D365).
//!
//! # Coordinates
//!
//! A state of the table is found from the mixture fraction Z (Bilger's,
//! [`super::flamelet::Bilger`]), the progress variable C = Σ_k w_k Y_k
//! (the weights of the case, for hydrogen the water), normalised as
//! c = (C − C_u(Z))/(C_b(Z) − C_u(Z)), and optionally the strain rate of
//! the flamelet a (the stretch coordinate of lean hydrogen: an unstretched
//! manifold over-predicts the consumption speed of lean hydrogen flames by
//! about 20 % and a stretched one brings it within 5 %, Porcarelli et al.
//! 2025, arXiv 2510.03324). A turbulent table adds the segregations of Z
//! and of c, S = φ''²/(φ̃ (1 − φ̃)), the variance over its largest value.
//!
//! - **premixed** (FGM): one freely propagating flame per equivalence ratio
//!   of the case; each is mapped onto c from the fresh mixture to the
//!   largest C of the flame (the states beyond, the slow recombination of
//!   the burnt gas, are left out). Between two flamelets the states at
//!   equal c are interpolated linearly in Z; outside the flammable range
//!   (between the leanest flamelet and the oxidiser, the richest and the
//!   fuel) they are blended linearly with the unburnt stream. With
//!   `strain_rates`, every equivalence ratio is solved again as a flame
//!   against its burnt products at each strain rate (the stretch axis; the
//!   unstretched flame is a = 0); each stretched flamelet is normalised by
//!   its own largest C (a stretched lean hydrogen flame burns above its
//!   adiabatic temperature), so C_b depends on Z and a.
//! - **diffusion** (FPV): counterflow diffusion flames at the strain rates
//!   of the case, the stable branch up to extinction (the last converged
//!   one), and the mixing line of the unburnt streams. At each Z the
//!   states are ordered by C and interpolated linearly in C between the
//!   flamelets, and between the most strained one and the mixing line (in
//!   place of the unstable branch, which is not computed). C_u is the
//!   mixing line, C_b the C of the least strained flamelet.
//!
//! # Variables
//!
//! Per state: temperature, density, molar mass, c_p, viscosity,
//! conductivity, the source of C ω̇_C = Σ w_k ω̇_k (kg/(m³ s)), the
//! diffusivity of C, the heat release, the enthalpy and every mass
//! fraction, and with `transported_species` (stage H4) the production and
//! the destruction of each of them, evaluated at the node's own state
//! (the split of [`kc::production_split`]: the reactions whose net rate
//! makes the species and those that use it up). The diffusivity of C of a premixed flamelet is the
//! flamelet's own, ρD_C = −j_C/(dC/dz) with j_C = Σ w_k j_k of its
//! mixture-averaged fluxes (λ/c_p where dC/dz is below 1 % of its
//! largest value), so that a one-dimensional flame of C alone with the
//! table burns at the speed of the detailed one ([`fgm_flame`]); the
//! preferential diffusion of the progress variable is in the table. For
//! a diffusion table it is λ/c_p. The temperature, the density and the
//! mixture properties of every node follow from its interpolated mass
//! fractions and enthalpy, so the states of the table are consistent.
//!
//! # Presumed PDFs
//!
//! A turbulent table integrates the laminar one over β-PDFs of Z and of c,
//! taken independent (the usual closure of the industrial FGM/FPV models):
//! P(x) = x^(α−1) (1 − x)^(β−1)/B(α, β), α = x̃ γ, β = (1 − x̃) γ,
//! γ = 1/S − 1. The laminar table is linear between its nodes, so the
//! integral is exact with the regularised incomplete beta function: over
//! [x_i, x_{i+1}], ∫P = I_{x_{i+1}}(α, β) − I_{x_i}(α, β) and ∫x P =
//! α/(α + β) (I_{x_{i+1}}(α + 1, β) − I_{x_i}(α + 1, β)). S → 0 is the
//! laminar value, S = 1 two peaks at 0 and 1. Favre means: the specific
//! volume, ω̇/ρ and the heat release/ρ are integrated, so that 1/ρ̄ =
//! ∫(1/ρ) P̃ and ω̄ = ρ̄ ∫(ω̇/ρ) P̃.
//!
//! # File
//!
//! A table is two files: `<name>.json`, the header (format
//! `foehncraft.flamelet-table`, the axes, the variables, the streams, the
//! progress weights, the flamelets it was built from) and `<name>.bin`,
//! the values as little-endian f64 in the order of the axes (mixture
//! fraction, its segregation, progress, its segregation, strain), the
//! variables last.

// the integrals over the table's axes: several arrays share their indices
#![allow(clippy::needless_range_loop)]

use super::equilibrium;
use super::flamelet::{self, Bilger, FlameKind, FlameletSection, Stream};
use super::mechanism::{Mechanism, bad};
use super::oned::{self, Problem};
use super::reactor;
use anyhow::Result;
use foehncraft_kernels::chemistry as kc;
use foehncraft_kernels::species as ks;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The kind of table.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum TableKind {
    /// Freely propagating premixed flamelets (FGM).
    #[default]
    Premixed,
    /// Counterflow diffusion flamelets (FPV).
    Diffusion,
}

/// `[table]`: how a table is built.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableSection {
    /// A built-in mechanism or a YAML mechanism file.
    pub mechanism: String,
    /// The kind of table.
    #[serde(default)]
    pub kind: TableKind,
    /// Pressure (Pa).
    #[serde(default = "p_std")]
    pub pressure: f64,
    /// The fuel stream (mole fractions).
    pub fuel: BTreeMap<String, f64>,
    /// The oxidiser stream (mole fractions).
    pub oxidiser: BTreeMap<String, f64>,
    /// The temperature of the fuel (K).
    pub fuel_temperature: f64,
    /// The temperature of the oxidiser (K).
    pub oxidiser_temperature: f64,
    /// The weights of the progress variable C = Σ w_k Y_k by species.
    pub progress_variable: BTreeMap<String, f64>,
    /// Premixed: the equivalence ratios of the flamelets.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub equivalence_ratios: Vec<f64>,
    /// Diffusion: the strain rates of the flamelets (1/s), ascending; past
    /// the last one that burns, the extinction is searched by bisection.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub strain_rates: Vec<f64>,
    /// Premixed: the Karlovitz numbers Ka = a δ_L/S_L of the stretched
    /// flamelets (the stretch axis, with the unstretched flame at 0),
    /// ascending; empty for an unstretched table. Each equivalence ratio
    /// is solved as a flame against its burnt products at the strain
    /// a = Ka S_L/δ_L of its own unstretched flame.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub karlovitz: Vec<f64>,
    /// Points of the progress axis.
    #[serde(default = "d_progress")]
    pub progress_points: usize,
    /// Diffusion: points of the mixture fraction axis.
    #[serde(default = "d_mixture")]
    pub mixture_fraction_points: usize,
    /// Premixed: points between the oxidiser and the leanest flamelet and
    /// between the richest flamelet and the fuel.
    #[serde(default = "d_ends")]
    pub end_points: usize,
    /// The segregations of the mixture fraction of a turbulent table
    /// (empty: laminar).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mixture_fraction_segregation: Vec<f64>,
    /// The segregations of the progress variable of a turbulent table.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub progress_segregation: Vec<f64>,
    /// The width of the flamelets' domain (m); of a diffusion table, the
    /// width at the first strain rate, the others scaled by
    /// (a_first/a)^(1/2) as the mixing layer.
    #[serde(default = "d_width")]
    pub width: f64,
    /// Species transport of the flamelets.
    #[serde(default)]
    pub transport: flamelet::Transport,
    /// Thermal diffusion of the light species.
    #[serde(default)]
    pub soret: bool,
    /// The grid of the flamelets.
    #[serde(default)]
    pub grid: flamelet::GridSection,
    /// Bands the table must meet.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check: Option<TableCheck>,
    /// Species too slow to follow the flamelets, such as NO (stage H4): the
    /// table also holds their production and their destruction
    /// (kg/(m³ s), `production_<name>` and `destruction_<name>`) at every
    /// node, for a transport equation of their own in the flow (Ihme &
    /// Pitsch 2008); their mass fractions in the table are the flamelets'.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub transported_species: Vec<String>,
    /// The heat-loss levels η of a non-adiabatic table (stage F1), starting
    /// at 0 (adiabatic) and ascending to at most 1: at level η a state has
    /// given up the share η of the sensible enthalpy of its adiabatic node
    /// above `floor_temperature`, h = h_ad − η (h_ad − h(Y_ad, T_floor)).
    /// Premixed tables take the states of burner-stabilised flamelets
    /// (`burner_flux_ratios`), which lose heat to the burner, between the
    /// adiabatic flame and the coolest of them; past the coolest one (and
    /// in diffusion tables past the adiabatic node) the composition
    /// freezes, the enthalpy goes on linearly to that of the frozen
    /// mixture at the floor temperature at η = 1, and the sources fade to
    /// zero there (quenched). Empty: adiabatic.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub heat_loss: Vec<f64>,
    /// Premixed tables with `heat_loss`: the mass fluxes of the
    /// burner-stabilised flamelets of each equivalence ratio, as fractions
    /// of the fresh mass flux ρ_u S_L of its free flame, descending in
    /// (0, 1) (the lower the flux, the closer the flame sits to the burner
    /// and the more heat it loses); default 0.7, 0.45, 0.3, 0.2, 0.12, 0.07.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub burner_flux_ratios: Vec<f64>,
    /// The temperature a state reaches at η = 1 (K); default the colder
    /// of the two streams.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub floor_temperature: Option<f64>,
}

fn p_std() -> f64 {
    101_325.0
}
fn d_progress() -> usize {
    51
}
fn d_mixture() -> usize {
    61
}
fn d_ends() -> usize {
    6
}
fn d_width() -> f64 {
    0.02
}

/// `[table.check]`: bands of a table.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableCheck {
    /// The largest relative difference of the flame speed of a premixed
    /// flame of C alone with the table from that of its detailed flamelet
    /// ([`fgm_flame`]), over the flamelets of the table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fgm_flame_speed: Option<f64>,
}

/// A table case file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableCase {
    /// The table.
    pub table: TableSection,
}

/// Reads a table case file.
pub fn read(path: &std::path::Path) -> Result<(TableCase, Option<std::path::PathBuf>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| bad("table", format!("{}: {e}", path.display())))?;
    let c: TableCase = toml::from_str(&text)
        .map_err(|e| bad("table", format!("{}: {}", path.display(), e.message())))?;
    Ok((c, path.parent().map(std::path::Path::to_path_buf)))
}

/// The fixed variables of a table, before the mass fractions.
pub const VARIABLES: [&str; 10] = [
    "temperature",
    "density",
    "molar_mass",
    "cp",
    "viscosity",
    "conductivity",
    "progress_source",
    "progress_diffusivity",
    "heat_release",
    "enthalpy",
];
/// Index of the temperature.
pub const V_T: usize = 0;
/// Index of the density.
pub const V_RHO: usize = 1;
/// Index of the molar mass.
pub const V_W: usize = 2;
/// Index of c_p.
pub const V_CP: usize = 3;
/// Index of the viscosity.
pub const V_MU: usize = 4;
/// Index of the conductivity.
pub const V_LAMBDA: usize = 5;
/// Index of the source of C (kg/(m³ s)).
pub const V_OMEGA: usize = 6;
/// Index of ρD_C (kg/(m s)).
pub const V_DIFF: usize = 7;
/// Index of the heat release (W/m³).
pub const V_HEAT: usize = 8;
/// Index of the enthalpy (J/kg).
pub const V_H: usize = 9;
/// Index of the first mass fraction.
pub const V_Y: usize = 10;

/// One axis of a table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Axis {
    /// `mixture_fraction`, `mixture_fraction_segregation`, `progress`,
    /// `progress_segregation`, `karlovitz` or `heat_loss`.
    pub name: String,
    /// The nodes, ascending.
    pub values: Vec<f64>,
}

/// A flamelet a table was built from.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct FlameletRow {
    /// Equivalence ratio (premixed; 0 for diffusion flamelets).
    pub equivalence_ratio: f64,
    /// Mixture fraction of the fresh mixture (premixed).
    pub mixture_fraction: f64,
    /// Strain rate (1/s; 0: a free flame).
    pub strain_rate: f64,
    /// Premixed: the Karlovitz number of the flamelet (0: a free flame).
    #[serde(default)]
    pub karlovitz: f64,
    /// Premixed, free flames: the thermal thickness (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// Flame speed (free) or consumption speed (stretched) (m/s).
    pub speed: Option<f64>,
    /// Largest temperature (K).
    pub max_temperature: f64,
    /// Points.
    pub points: usize,
    /// The flame speed of a flame of C alone with the laminar table
    /// (free flames; [`fgm_flame`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fgm_speed: Option<f64>,
    /// A burner-stabilised flamelet of the heat-loss levels (stage F1):
    /// its mass flux as a fraction of ρ_u S_L of the free flame.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub burner_flux_ratio: Option<f64>,
}

/// The header of a table file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Header {
    /// `foehncraft.flamelet-table`.
    pub format: String,
    /// Version of the format.
    pub version: u32,
    /// The kind.
    pub kind: TableKind,
    /// The mechanism.
    pub mechanism: String,
    /// Its species.
    pub species: Vec<String>,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Mass fractions and temperature of the fuel.
    pub fuel: (Vec<f64>, f64),
    /// Mass fractions and temperature of the oxidiser.
    pub oxidiser: (Vec<f64>, f64),
    /// The weights of C per species.
    pub progress_weights: Vec<f64>,
    /// The stoichiometric mixture fraction.
    pub stoichiometric_mixture_fraction: f64,
    /// The axes: mixture fraction, its segregation, progress, its
    /// segregation, the Karlovitz number, the heat-loss level (version 2;
    /// a table of version 1 has the first five).
    pub axes: Vec<Axis>,
    /// The variables.
    pub variables: Vec<String>,
    /// The mean C_u over (Z̃, S_Z), the mixture fraction axes.
    pub progress_unburnt: Vec<f64>,
    /// The mean C_b over (Z̃, S_Z, a).
    pub progress_burnt: Vec<f64>,
    /// The flamelets.
    pub flamelets: Vec<FlameletRow>,
    /// Premixed: the speed S_L (m/s) of the unstretched flame over the
    /// mixture fraction axis (interpolated between the flamelets, held
    /// outside them), to turn a strain rate into a Karlovitz number.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub laminar_speed: Vec<f64>,
    /// Premixed: the thermal thickness δ_L (m) of the unstretched flame
    /// over the mixture fraction axis.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub laminar_thickness: Vec<f64>,
    /// Stage F1: the temperature of the heat-loss level η = 1 (K), of a
    /// table with heat-loss levels.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub floor_temperature: Option<f64>,
    /// The file of the values, next to the header.
    pub data: String,
}

/// A table in memory.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// The header.
    pub header: Header,
    /// The values.
    pub data: Vec<f64>,
}

/// One flamelet as a curve in C: the states up to its largest C.
struct Curve {
    c: Vec<f64>,
    /// Per point: Y (K), h, ω̇_C, ρD_C, heat release.
    y: Vec<Vec<f64>>,
    h: Vec<f64>,
    omega: Vec<f64>,
    diff: Vec<f64>,
    heat: Vec<f64>,
}

/// A state of a node before its thermodynamics: Y, h, ω̇_C, ρD_C, heat.
#[derive(Debug, Clone)]
struct Raw {
    y: Vec<f64>,
    h: f64,
    omega: f64,
    diff: f64,
    heat: f64,
}

impl Raw {
    fn blend(a: &Raw, b: &Raw, w: f64) -> Raw {
        Raw {
            y: a.y.iter().zip(&b.y).map(|(p, q)| p + w * (q - p)).collect(),
            h: a.h + w * (b.h - a.h),
            omega: a.omega + w * (b.omega - a.omega),
            diff: a.diff + w * (b.diff - a.diff),
            heat: a.heat + w * (b.heat - a.heat),
        }
    }
}

fn progress_of(w: &[f64], y: &[f64]) -> f64 {
    w.iter().zip(y).map(|(w, y)| w * y).sum()
}

/// The curve of a premixed flamelet profile, from the inflow to its
/// largest C.
fn premixed_curve(p: &flamelet::Profile, w: &[f64], m: &Mechanism, fresh: &Stream) -> Curve {
    let n = p.z.len();
    let cs: Vec<f64> = p.mass_fractions.iter().map(|y| progress_of(w, y)).collect();
    let jmax = (0..n).max_by(|&a, &b| cs[a].total_cmp(&cs[b])).unwrap_or(0);
    let dcmax = (0..n - 1)
        .map(|j| ((cs[j + 1] - cs[j]) / (p.z[j + 1] - p.z[j])).abs())
        .fold(0.0, f64::max);
    let mut cur = Curve {
        c: vec![],
        y: vec![],
        h: vec![],
        omega: vec![],
        diff: vec![],
        heat: vec![],
    };
    // the fresh mixture first: the inflow point holds what diffused
    // against the flow
    let c_fresh = progress_of(w, &fresh.y);
    if c_fresh < cs[0] {
        cur.c.push(c_fresh);
        cur.h.push(equilibrium::enthalpy(m, &fresh.y, fresh.t));
        cur.omega.push(0.0);
        cur.diff.push(p.conductivity[0] / p.cp[0]);
        cur.heat.push(0.0);
        cur.y.push(fresh.y.clone());
    }
    let mut last = cur.c.last().copied().unwrap_or(f64::NEG_INFINITY);
    for j in 0..=jmax {
        if cs[j] <= last {
            continue;
        }
        last = cs[j];
        let y = &p.mass_fractions[j];
        let t = p.temperature[j];
        // dC/dz at the point, central inside
        let (a, b) = (j.saturating_sub(1), (j + 1).min(n - 1));
        let dc = (cs[b] - cs[a]) / (p.z[b] - p.z[a]);
        let jc: f64 = w.iter().zip(&p.diffusive_flux[j]).map(|(w, f)| w * f).sum();
        let unity = p.conductivity[j] / p.cp[j];
        let diff = if dc.abs() > 0.01 * dcmax {
            (-jc / dc).max(0.05 * unity)
        } else {
            unity
        };
        cur.c.push(cs[j]);
        cur.h.push(equilibrium::enthalpy(m, y, t));
        cur.omega
            .push(w.iter().zip(&p.production[j]).map(|(w, o)| w * o).sum());
        cur.diff.push(diff);
        cur.heat.push(p.heat_release[j]);
        cur.y.push(y.clone());
    }
    cur
}

impl Curve {
    fn c0(&self) -> f64 {
        self.c[0]
    }
    fn c1(&self) -> f64 {
        *self.c.last().unwrap_or(&0.0)
    }
    /// The state at C (held at the ends).
    fn at(&self, c: f64) -> Raw {
        let n = self.c.len();
        let i = match self.c.iter().position(|&v| v >= c) {
            None => n - 1,
            Some(0) => 0,
            Some(i) => i,
        };
        let (a, b, w) = if i == 0 || self.c[i] <= c {
            (i, i, 0.0)
        } else {
            let w = (c - self.c[i - 1]) / (self.c[i] - self.c[i - 1]);
            (i - 1, i, w)
        };
        let lin = |v: &[f64]| v[a] + w * (v[b] - v[a]);
        Raw {
            y: self.y[a]
                .iter()
                .zip(&self.y[b])
                .map(|(p, q)| p + w * (q - p))
                .collect(),
            h: lin(&self.h),
            omega: lin(&self.omega),
            diff: lin(&self.diff),
            heat: lin(&self.heat),
        }
    }
}

/// The properties of a node from its mass fractions and enthalpy.
fn finish(m: &Mechanism, wilke: &[f64], p: f64, r: &Raw, t_guess: f64, out: &mut [f64]) {
    let y: Vec<f64> = r.y.iter().map(|v| v.max(0.0)).collect();
    let s: f64 = y.iter().sum::<f64>().max(1e-30);
    let y: Vec<f64> = y.iter().map(|v| v / s).collect();
    let t = flamelet::temperature_of(m, &y, r.h, t_guess);
    let mix = ks::mixture_with(&m.data, wilke, &y, t);
    out[V_T] = t;
    out[V_W] = mix.molar_mass;
    out[V_RHO] = p * mix.molar_mass / (ks::R * t);
    out[V_CP] = mix.cp;
    out[V_MU] = mix.viscosity;
    out[V_LAMBDA] = mix.conductivity;
    out[V_OMEGA] = r.omega;
    out[V_DIFF] = r.diff;
    out[V_HEAT] = r.heat;
    out[V_H] = r.h;
    out[V_Y..V_Y + y.len()].copy_from_slice(&y);
}

/// The state of a stream as a node (no reaction).
fn stream_raw(m: &Mechanism, s: &Stream, wilke: &[f64]) -> Raw {
    let mix = ks::mixture_with(&m.data, wilke, &s.y, s.t);
    Raw {
        y: s.y.clone(),
        h: equilibrium::enthalpy(m, &s.y, s.t),
        omega: 0.0,
        diff: mix.conductivity / mix.cp,
        heat: 0.0,
    }
}

/// What a build reports along the way.
pub type Progress<'a> = &'a mut dyn FnMut(&str);

/// The flamelet section of one flame of a table.
fn flame_section(t: &TableSection, kind: FlameKind) -> FlameletSection {
    FlameletSection {
        mechanism: t.mechanism.clone(),
        kind,
        pressure: t.pressure,
        fuel: t.fuel.clone(),
        oxidiser: t.oxidiser.clone(),
        equivalence_ratio: None,
        temperature: None,
        fuel_temperature: Some(t.fuel_temperature),
        oxidiser_temperature: Some(t.oxidiser_temperature),
        strain_rate: None,
        mass_flux: None,
        width: t.width,
        speed_guess: 0.5,
        transport: t.transport,
        soret: t.soret,
        convection: flamelet::Convection::Central,
        grid: t.grid,
        rtol: 1e-5,
        check: None,
    }
}

/// Checks a table section.
fn validate(t: &TableSection) -> Result<()> {
    let fin = |v: f64| v.is_finite() && v > 0.0;
    if !(fin(t.pressure) && fin(t.fuel_temperature) && fin(t.oxidiser_temperature) && fin(t.width))
    {
        return Err(bad(
            "table",
            "pressure, temperatures and width must be finite and > 0",
        ));
    }
    if !(3..=401).contains(&t.progress_points) || !(5..=401).contains(&t.mixture_fraction_points) {
        return Err(bad(
            "table.progress_points",
            "progress_points must lie in 3 … 401 and mixture_fraction_points in 5 … 401",
        ));
    }
    if t.end_points > 50 {
        return Err(bad("table.end_points", "end_points must be ≤ 50"));
    }
    for (key, v) in [
        (
            "table.mixture_fraction_segregation",
            &t.mixture_fraction_segregation,
        ),
        ("table.progress_segregation", &t.progress_segregation),
    ] {
        if v.iter().any(|s| !(*s >= 0.0 && *s <= 1.0)) || v.windows(2).any(|w| w[1] <= w[0]) {
            return Err(bad(key, "segregations must ascend within [0, 1]"));
        }
        if !v.is_empty() && v[0] != 0.0 {
            return Err(bad(
                key,
                "the first segregation must be 0 (the laminar state)",
            ));
        }
        if v.len() > 40 {
            return Err(bad(key, "at most 40 segregations"));
        }
    }
    if t.strain_rates.iter().any(|a| !fin(*a)) || t.strain_rates.windows(2).any(|w| w[1] <= w[0]) {
        return Err(bad(
            "table.strain_rates",
            "strain rates must be > 0 and ascend",
        ));
    }
    match t.kind {
        TableKind::Premixed => {
            if t.equivalence_ratios.len() < 2
                || t.equivalence_ratios.iter().any(|p| !fin(*p))
                || t.equivalence_ratios.windows(2).any(|w| w[1] <= w[0])
            {
                return Err(bad(
                    "table.equivalence_ratios",
                    "a premixed table needs at least two ascending equivalence ratios > 0",
                ));
            }
            if !t.strain_rates.is_empty() {
                return Err(bad(
                    "table.strain_rates",
                    "a premixed table is stretched by `karlovitz`, not by strain rates",
                ));
            }
            if t.karlovitz.len() > 20
                || t.karlovitz.iter().any(|k| !fin(*k))
                || t.karlovitz.windows(2).any(|w| w[1] <= w[0])
            {
                return Err(bad(
                    "table.karlovitz",
                    "at most 20 Karlovitz numbers, > 0 and ascending",
                ));
            }
        }
        TableKind::Diffusion => {
            if t.strain_rates.len() < 2 {
                return Err(bad(
                    "table.strain_rates",
                    "a diffusion table needs at least two strain rates",
                ));
            }
            if !t.karlovitz.is_empty() {
                return Err(bad(
                    "table.karlovitz",
                    "`karlovitz` stretches premixed tables only",
                ));
            }
        }
    }
    if t.progress_variable.is_empty() {
        return Err(bad("table.progress_variable", "give the weights of C"));
    }
    if !t.heat_loss.is_empty() {
        let h = &t.heat_loss;
        if h[0] != 0.0
            || h.iter().any(|v| !(*v >= 0.0 && *v <= 1.0))
            || h.windows(2).any(|w| w[1] <= w[0])
            || h.len() > 20
        {
            return Err(bad(
                "table.heat_loss",
                "heat-loss levels start at 0 (adiabatic) and ascend to at most 1, at most 20",
            ));
        }
    }
    if !t.burner_flux_ratios.is_empty() {
        let b = &t.burner_flux_ratios;
        if t.heat_loss.is_empty() || t.kind != TableKind::Premixed {
            return Err(bad(
                "table.burner_flux_ratios",
                "burner flamelets are the heat-loss levels of premixed tables: give `heat_loss`",
            ));
        }
        if b.iter().any(|v| !(*v > 0.0 && *v < 1.0))
            || b.windows(2).any(|w| w[1] >= w[0])
            || b.len() > 12
        {
            return Err(bad(
                "table.burner_flux_ratios",
                "the burner flux ratios descend in (0, 1), at most 12",
            ));
        }
    }
    if let Some(tf) = t.floor_temperature
        && !(tf.is_finite() && tf > 100.0)
    {
        return Err(bad(
            "table.floor_temperature",
            "the floor temperature must be finite and above 100 K",
        ));
    }
    Ok(())
}

/// The equivalence-ratio order of the solves: from the one nearest 1
/// outwards, each started from its neighbour.
fn solve_order(phis: &[f64]) -> Vec<(usize, Option<usize>)> {
    let n = phis.len();
    let mid = (0..n)
        .min_by(|&a, &b| (phis[a] - 1.0).abs().total_cmp(&(phis[b] - 1.0).abs()))
        .unwrap_or(0);
    let mut out = vec![(mid, None)];
    for i in (0..mid).rev() {
        out.push((i, Some(i + 1)));
    }
    for i in mid + 1..n {
        out.push((i, Some(i - 1)));
    }
    out
}

/// Builds the table of `case`; `base` is the folder of relative mechanism
/// files.
pub fn build(case: &TableCase, base: Option<&std::path::Path>, log: Progress) -> Result<Table> {
    Ok(build_with_starts(case, base, log)?.0)
}

/// [`build`], with the starts of the flames of C alone of the free
/// flamelets.
pub fn build_with_starts(
    case: &TableCase,
    base: Option<&std::path::Path>,
    log: Progress,
) -> Result<(Table, Vec<FgmStart>)> {
    let t = &case.table;
    validate(t)?;
    let m = Mechanism::load(&t.mechanism, base)?;
    let k = m.len();
    let mut wilke = vec![0.0; k * k];
    ks::wilke_pairs(&m.data, &mut wilke);
    let mut w = vec![0.0; k];
    for (s, v) in &t.progress_variable {
        let i = m.index(s).ok_or_else(|| {
            bad(
                "table.progress_variable",
                format!("`{s}` is not a species of {}", m.name),
            )
        })?;
        w[i] = *v;
    }
    let mole = |map: &BTreeMap<String, f64>, key: &str| -> Result<Vec<f64>> {
        let mut v = vec![0.0; k];
        for (s, x) in map {
            let i = m
                .index(s)
                .ok_or_else(|| bad(key, format!("`{s}` is not a species of {}", m.name)))?;
            v[i] = *x;
        }
        let sum: f64 = v.iter().sum();
        if !(sum > 0.0) {
            return Err(bad(key, "the fractions sum to zero"));
        }
        Ok(reactor::mass_of_mole(
            &m,
            &v.iter().map(|x| x / sum).collect::<Vec<_>>(),
        ))
    };
    let fuel = Stream {
        y: mole(&t.fuel, "table.fuel")?,
        t: t.fuel_temperature,
    };
    let ox = Stream {
        y: mole(&t.oxidiser, "table.oxidiser")?,
        t: t.oxidiser_temperature,
    };
    let bil = Bilger::new(&m, &ox.y, &fuel.y)?;
    let zst = bil.stoichiometric();
    let np = t.progress_points;
    // clustered at both ends: the source of C rises steeply from the
    // fresh mixture and the burnt states relax slowly
    let cgrid: Vec<f64> = (0..np)
        .map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / (np - 1) as f64).cos()))
        .collect();
    let mut rows = Vec::new();
    let mut starts = Vec::new();
    let nvar = V_Y + k;
    // laminar table: [Z][c][a][var], C_u[Z], C_b[Z][a]
    let Laminar {
        zaxis,
        aaxis,
        lam,
        cu,
        cb,
        sl,
        dl,
        cooled,
    } = match t.kind {
        TableKind::Premixed => premixed(
            t,
            &m,
            &wilke,
            &w,
            &fuel,
            &ox,
            &bil,
            &cgrid,
            &mut rows,
            &mut starts,
            base,
            log,
        )?,
        TableKind::Diffusion => diffusion(
            t, &m, &wilke, &w, &fuel, &ox, &bil, &cgrid, &mut rows, base, log,
        )?,
    };
    // the production and destruction of the transported species at the
    // state of every node (stage H4)
    let slow = transported_indices(t, &m)?;
    let mut lam = lam;
    let mut cooled = cooled;
    if !slow.is_empty() {
        let prog = m.program();
        let mut work = vec![0.0; kc::rates_work_len(k)];
        let mut conc = vec![0.0; k];
        let burnt = cooled.iter_mut().flatten().flatten();
        for node in lam.iter_mut().flatten().flatten().chain(burnt) {
            let (temp, y) = (node[V_T], node[V_Y..V_Y + k].to_vec());
            kc::concentrations(prog.species, t.pressure, temp, &y, &mut conc);
            for &i in &slow {
                let (made, used) = kc::production_split(&prog, temp, &conc, i, &mut work);
                let mw = m.data[i].molar_mass;
                node.push(made * mw);
                node.push(used * mw);
            }
        }
    }
    let nvar = nvar + 2 * slow.len();
    // the heat-loss levels (stage F1): [Z][c][Ka × η]
    let levels = if t.heat_loss.is_empty() {
        vec![0.0]
    } else {
        t.heat_loss.clone()
    };
    let t_floor = t.floor_temperature.unwrap_or(fuel.t.min(ox.t));
    let ne = levels.len();
    if ne > 1 {
        log(&format!("heat-loss levels {levels:?} down to {t_floor} K"));
        lam = heat_loss_levels(
            &lam,
            &cooled,
            &m,
            &wilke,
            t.pressure,
            &levels,
            t_floor,
            slow.len(),
        );
    }
    let rates: Vec<usize> = [V_OMEGA, V_HEAT]
        .into_iter()
        .chain((0..2 * slow.len()).map(|j| V_Y + k + j))
        .collect();
    let na = aaxis.len();
    let sz = if t.mixture_fraction_segregation.is_empty() {
        vec![0.0]
    } else {
        t.mixture_fraction_segregation.clone()
    };
    let sc = if t.progress_segregation.is_empty() {
        vec![0.0]
    } else {
        t.progress_segregation.clone()
    };
    let turbulent = sz.len() > 1 || sc.len() > 1;
    if turbulent {
        log(&format!(
            "integrating over beta PDFs: {} x {} segregations",
            sz.len(),
            sc.len()
        ));
    }
    // C_u and C_b do not depend on the heat loss (the composition of a
    // node is that of its adiabatic state): integrated over Ka × η as one
    // axis and taken at η = 0
    let cb_e: Vec<Vec<f64>> = cb
        .iter()
        .map(|v| v.iter().flat_map(|&x| std::iter::repeat_n(x, ne)).collect())
        .collect();
    let (data, cu_t, cb_e_t) = integrate(
        &lam,
        &cu,
        &cb_e,
        &zaxis,
        &cgrid,
        na * ne,
        nvar,
        &rates,
        &sz,
        &sc,
    );
    let cb_t: Vec<f64> = cb_e_t.iter().step_by(ne).copied().collect();
    let mut variables: Vec<String> = VARIABLES.iter().map(|s| s.to_string()).collect();
    variables.extend(m.species.iter().map(|s| format!("Y_{s}")));
    for &i in &slow {
        variables.push(format!("production_{}", m.species[i]));
        variables.push(format!("destruction_{}", m.species[i]));
    }
    let header = Header {
        format: "foehncraft.flamelet-table".into(),
        version: 2,
        kind: t.kind,
        mechanism: m.name.clone(),
        species: m.species.clone(),
        pressure: t.pressure,
        fuel: (fuel.y.clone(), fuel.t),
        oxidiser: (ox.y.clone(), ox.t),
        progress_weights: w,
        stoichiometric_mixture_fraction: zst,
        axes: vec![
            Axis {
                name: "mixture_fraction".into(),
                values: zaxis,
            },
            Axis {
                name: "mixture_fraction_segregation".into(),
                values: sz,
            },
            Axis {
                name: "progress".into(),
                values: cgrid,
            },
            Axis {
                name: "progress_segregation".into(),
                values: sc,
            },
            Axis {
                name: "karlovitz".into(),
                values: aaxis,
            },
            Axis {
                name: "heat_loss".into(),
                values: levels,
            },
        ],
        variables,
        progress_unburnt: cu_t,
        progress_burnt: cb_t,
        flamelets: rows,
        laminar_speed: sl,
        laminar_thickness: dl,
        floor_temperature: (ne > 1).then_some(t_floor),
        data: String::new(),
    };
    Ok((Table { header, data }, starts))
}

/// The heat-loss levels of a laminar table (stage F1): every node of
/// `lam` ([Z][c][Ka][var], the transported species' production and
/// destruction after the mass fractions) at each level η of `levels`,
/// returned as [Z][c][Ka × η][var] (η inner). Up to the coolest burner
/// state level η has the enthalpy h = h_ad − η (h_ad − h(Y_ad, T_floor))
/// (no loss where the adiabatic node is at or below the floor). The burner-stabilised flamelets `cooled`
/// ([flux][Z][c][var], unstretched) sit at the levels their own enthalpy
/// gives at the node's progress; between them and the adiabatic node the
/// mass fractions and sources are linear in η. Past the coolest one (and
/// with no burner flames, as in diffusion tables or stretched nodes, past
/// the adiabatic node) the mass fractions freeze, the enthalpy goes on
/// linearly to that of the frozen mixture at the floor temperature at
/// η = 1 (so that η = 1 is the floor whatever the composition), and the
/// sources (ω̇_C,
/// the heat release, the transported species' production and
/// destruction) fade linearly to zero at η = 1: a state cooled that far is
/// quenched; the kinetics of a cooled state that kept the radicals of a hot
/// one would rise with the loss. Temperature, density and mixture
/// properties follow from (Y, h); ρD_C of a frozen state scales with λ/c_p.
/// Level 0 is the node itself, bit for bit.
#[allow(clippy::too_many_arguments)]
fn heat_loss_levels(
    lam: &[Vec<Vec<Vec<f64>>>],
    cooled: &[Vec<Vec<Vec<f64>>>],
    m: &Mechanism,
    wilke: &[f64],
    p: f64,
    levels: &[f64],
    t_floor: f64,
    nslow: usize,
) -> Vec<Vec<Vec<Vec<f64>>>> {
    use rayon::prelude::*;
    let k = m.len();
    let rates: Vec<usize> = [V_OMEGA, V_HEAT]
        .into_iter()
        .chain((0..2 * nslow).map(|j| V_Y + k + j))
        .collect();
    lam.par_iter()
        .enumerate()
        .map(|(iz, row)| {
            row.iter()
                .enumerate()
                .map(|(ic, cnodes)| {
                    let mut out = Vec::with_capacity(cnodes.len() * levels.len());
                    for (ia, node) in cnodes.iter().enumerate() {
                        let y0 = &node[V_Y..V_Y + k];
                        let (t0, h0) = (node[V_T], node[V_H]);
                        let span = (h0 - equilibrium::enthalpy(m, y0, t_floor)).max(0.0);
                        // the states of this node by level, η ascending
                        let mut curve: Vec<(f64, &[f64])> = vec![(0.0, node)];
                        if ia == 0 && span > 0.0 {
                            for b in cooled {
                                let v = &b[iz][ic];
                                let e = (h0 - v[V_H]) / span;
                                let last = curve.last().map_or(0.0, |c| c.0);
                                if e > last + 1e-6 && e < 1.0 - 1e-6 {
                                    curve.push((e, v));
                                }
                            }
                        }
                        for &eta in levels {
                            if eta == 0.0 || span == 0.0 {
                                out.push(node.clone());
                                continue;
                            }
                            let (el, last) = *curve.last().expect("curve");
                            let mut v: Vec<f64> = if eta >= el {
                                // frozen, the sources faded to zero at η = 1
                                let mut v = last.to_vec();
                                let f = (1.0 - eta) / (1.0 - el);
                                for &r in &rates {
                                    v[r] *= f;
                                }
                                v
                            } else {
                                let i = curve.iter().position(|c| c.0 > eta).unwrap_or(1);
                                let ((ea, a), (eb, b)) = (curve[i - 1], curve[i]);
                                let wt = (eta - ea) / (eb - ea);
                                a.iter().zip(b).map(|(x, y)| x + wt * (y - x)).collect()
                            };
                            let y: Vec<f64> = v[V_Y..V_Y + k].iter().map(|q| q.max(0.0)).collect();
                            let sum: f64 = y.iter().sum::<f64>().max(1e-30);
                            let y: Vec<f64> = y.iter().map(|q| q / sum).collect();
                            let h = if eta > el {
                                // frozen: on to the floor temperature with
                                // the frozen composition at η = 1
                                let (h1, hf) =
                                    (h0 - el * span, equilibrium::enthalpy(m, &y, t_floor));
                                h1 + (eta - el) / (1.0 - el) * (hf - h1)
                            } else {
                                h0 - eta * span
                            };
                            let tt = flamelet::temperature_of(m, &y, h, v[V_T].min(t0));
                            let mix = ks::mixture_with(&m.data, wilke, &y, tt);
                            if eta >= el {
                                v[V_DIFF] *= (mix.conductivity / mix.cp) / (v[V_LAMBDA] / v[V_CP]);
                            }
                            v[V_T] = tt;
                            v[V_W] = mix.molar_mass;
                            v[V_RHO] = p * mix.molar_mass / (ks::R * tt);
                            v[V_CP] = mix.cp;
                            v[V_MU] = mix.viscosity;
                            v[V_LAMBDA] = mix.conductivity;
                            v[V_H] = h;
                            v[V_Y..V_Y + k].copy_from_slice(&y);
                            out.push(v);
                        }
                    }
                    out
                })
                .collect()
        })
        .collect()
}

/// The mechanism indices of `[table] transported_species` (CHM001 for a
/// species that is not in the mechanism or named twice).
fn transported_indices(t: &TableSection, m: &Mechanism) -> Result<Vec<usize>> {
    let mut out = Vec::new();
    for s in &t.transported_species {
        let i = m.index(s).ok_or_else(|| {
            bad(
                "table.transported_species",
                format!("`{s}` is not a species of {}", m.name),
            )
        })?;
        if out.contains(&i) {
            return Err(bad(
                "table.transported_species",
                format!("`{s}` is named twice"),
            ));
        }
        out.push(i);
    }
    Ok(out)
}

/// A laminar table: [Z][c][Ka][variable], C_u per Z, C_b per Z and Ka,
/// and of a premixed table S_L and δ_L per Z.
struct Laminar {
    zaxis: Vec<f64>,
    aaxis: Vec<f64>,
    lam: Vec<Vec<Vec<Vec<f64>>>>,
    cu: Vec<f64>,
    cb: Vec<Vec<f64>>,
    sl: Vec<f64>,
    dl: Vec<f64>,
    /// Premixed tables with heat loss: the burner-stabilised flamelets,
    /// [flux ratio][Z][c][variable], at the progress of the adiabatic
    /// flame (Ka = 0).
    cooled: Vec<Vec<Vec<Vec<f64>>>>,
}

/// The streams at the ends of the Z axis of a premixed table.
struct ZEnds<'a> {
    ox: &'a Stream,
    fuel: &'a Stream,
    ox_raw: &'a Raw,
    fu_raw: &'a Raw,
    c_ox: f64,
    c_fu: f64,
}

/// The nodes [Z][c][variable] of a premixed table from one curve per
/// flamelet, `cur(i)`, sampled at the normalised progress c over the range
/// `rng(i)` of C (the curve's own, or the adiabatic flame's for a burner
/// flame), blended at equal c between the flamelets and with the streams
/// at the ends; with C_u and C_b of the range per Z.
#[allow(clippy::too_many_arguments)]
fn z_nodes<'c>(
    m: &Mechanism,
    wilke: &[f64],
    p: f64,
    ends: &ZEnds,
    zaxis: &[f64],
    zf: &[f64],
    cgrid: &[f64],
    cur: &dyn Fn(usize) -> &'c Curve,
    rng: &dyn Fn(usize) -> (f64, f64),
) -> (Vec<Vec<Vec<f64>>>, Vec<f64>, Vec<f64>) {
    let nf = zf.len();
    let nvar = V_Y + m.len();
    let (c_ox, c_fu) = (ends.c_ox, ends.c_fu);
    let mut nodes = vec![vec![vec![0.0; nvar]; cgrid.len()]; zaxis.len()];
    let mut cu = vec![0.0; zaxis.len()];
    let mut cb = vec![0.0; zaxis.len()];
    for (iz, &z) in zaxis.iter().enumerate() {
        // the bracketing flamelets (or a stream) and the weight
        let pos = zf.iter().position(|&v| v >= z - 1e-15);
        let (c_u, c_b, state): (f64, f64, Box<dyn Fn(f64) -> Raw>) = match pos {
            Some(0) if z < zf[0] - 1e-15 => {
                let wz = z / zf[0];
                let c0 = cur(0);
                let (a0, a1) = rng(0);
                let oxr = ends.ox_raw.clone();
                (
                    c_ox + wz * (a0 - c_ox),
                    c_ox + wz * (a1 - c_ox),
                    Box::new(move |c| Raw::blend(&oxr, &c0.at(a0 + c * (a1 - a0)), wz)),
                )
            }
            Some(i) if (zf[i] - z).abs() <= 1e-15 || i == 0 => {
                let ci = cur(i);
                let (a0, a1) = rng(i);
                (a0, a1, Box::new(move |c| ci.at(a0 + c * (a1 - a0))))
            }
            Some(i) => {
                let wz = (z - zf[i - 1]) / (zf[i] - zf[i - 1]);
                let (pc, qc) = (cur(i - 1), cur(i));
                let ((p0, p1), (q0, q1)) = (rng(i - 1), rng(i));
                (
                    p0 + wz * (q0 - p0),
                    p1 + wz * (q1 - p1),
                    Box::new(move |c| {
                        Raw::blend(&pc.at(p0 + c * (p1 - p0)), &qc.at(q0 + c * (q1 - q0)), wz)
                    }),
                )
            }
            None => {
                let wz = (z - zf[nf - 1]) / (1.0 - zf[nf - 1]);
                let cl = cur(nf - 1);
                let (a0, a1) = rng(nf - 1);
                let fur = ends.fu_raw.clone();
                (
                    a0 + wz * (c_fu - a0),
                    a1 + wz * (c_fu - a1),
                    Box::new(move |c| Raw::blend(&cl.at(a0 + c * (a1 - a0)), &fur, wz)),
                )
            }
        };
        cu[iz] = c_u;
        cb[iz] = c_b;
        let tg = flamelet::mix(m, ends.ox, ends.fuel, z.clamp(0.0, 1.0)).t;
        for (ic, &c) in cgrid.iter().enumerate() {
            let r = state(c);
            finish(m, wilke, p, &r, tg, &mut nodes[iz][ic]);
        }
    }
    (nodes, cu, cb)
}

/// The laminar table of a premixed case.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn premixed(
    t: &TableSection,
    m: &Mechanism,
    wilke: &[f64],
    w: &[f64],
    fuel: &Stream,
    ox: &Stream,
    bil: &Bilger,
    cgrid: &[f64],
    rows: &mut Vec<FlameletRow>,
    fgm: &mut Vec<FgmStart>,
    base: Option<&std::path::Path>,
    log: Progress,
) -> Result<Laminar> {
    let k = m.len();
    let nvar = V_Y + k;
    let phis = &t.equivalence_ratios;
    let nf = phis.len();
    let mut aaxis = vec![0.0];
    aaxis.extend(t.karlovitz.iter().copied());
    let na = aaxis.len();
    // curves[ka][flamelet]
    let mut curves: Vec<Vec<Option<Curve>>> =
        (0..na).map(|_| (0..nf).map(|_| None).collect()).collect();
    let mut zf = vec![0.0; nf];
    let mut fresh = vec![None; nf];
    let mut sl = vec![0.0; nf];
    let mut dl = vec![0.0; nf];
    // the unstretched flames, each from its neighbour
    let mut starts: Vec<Option<flamelet::Start>> = vec![None; nf];
    for (i, from) in solve_order(phis) {
        let phi = phis[i];
        let mut sec = flame_section(t, FlameKind::Free);
        sec.equivalence_ratio = Some(phi);
        // the fresh mixture: fuel and oxidiser mixed at Z, with the mixed
        // enthalpy
        let y_u = flamelet::fresh_mixture(m, &sec)?;
        let z = bil.of(&y_u);
        let tu = flamelet::mix(m, ox, fuel, z).t;
        sec.temperature = Some(tu);
        sec.speed_guess = from
            .and_then(|f| rows.iter().find(|r| r.equivalence_ratio == phis[f]))
            .and_then(|r| r.speed)
            .unwrap_or(1.0);
        let su = flamelet::setup(&sec, base)?;
        let start = from.and_then(|f| starts[f].as_ref());
        let (prof, _, st) = match flamelet::solve(&sec, &su, start) {
            Ok(v) => v,
            Err(e) if start.is_some() => {
                log(&format!(
                    "phi {phi}: from its neighbour failed ({e:#}), again from the start"
                ));
                flamelet::solve(&sec, &su, None)?
            }
            Err(e) => return Err(e),
        };
        let res = flamelet::result(&sec, &su, prof.clone(), [0; 4], 0.0);
        let (Some(speed), Some(thick)) = (res.flame_speed, res.thermal_thickness) else {
            return Err(bad(
                "table.equivalence_ratios",
                format!("phi {phi}: the flamelet has no flame speed"),
            ));
        };
        log(&format!(
            "flamelet phi {phi:.3} Z {z:.5}: {} points, S_L {speed:.5} m/s, \
             thickness {:.4} mm, T max {:.1} K",
            res.points,
            thick * 1e3,
            res.max_temperature
        ));
        rows.push(FlameletRow {
            equivalence_ratio: phi,
            mixture_fraction: z,
            strain_rate: 0.0,
            karlovitz: 0.0,
            thickness: Some(thick),
            speed: Some(speed),
            max_temperature: res.max_temperature,
            points: res.points,
            fgm_speed: None,
            burner_flux_ratio: None,
        });
        zf[i] = z;
        sl[i] = speed;
        dl[i] = thick;
        let fr = Stream { y: y_u, t: tu };
        curves[0][i] = Some(premixed_curve(&prof, w, m, &fr));
        fresh[i] = Some(fr);
        fgm.push(FgmStart {
            mixture_fraction: z,
            grid: prof.z.clone(),
            progress: prof
                .mass_fractions
                .iter()
                .map(|y| progress_of(w, y))
                .collect(),
            mass_flux: prof.mass_flux[0],
        });
        starts[i] = Some(st);
    }
    // the stretched flames: against their own burnt products at
    // a = Ka S_L/δ_L, from the most stretched (the smallest domain) down,
    // each from the one of the next higher Ka scaled, on a domain wide
    // enough that the fresh gas enters at ≥ 2 S_L (u = a L/4): the
    // distance of the flame from the stagnation plane goes as S_L/a, so
    // does the domain
    for i in 0..nf {
        let phi = phis[i];
        let mut prev: Option<(flamelet::Start, f64, f64)> = None;
        for (ia, &ka) in aaxis.iter().enumerate().skip(1).rev() {
            let a = ka * sl[i] / dl[i];
            let mut sec = flame_section(t, FlameKind::CounterflowPremixed);
            sec.equivalence_ratio = Some(phi);
            sec.temperature = fresh[i].as_ref().map(|f| f.t);
            sec.strain_rate = Some(a);
            sec.width = t.width.max(8.0 * dl[i] / ka);
            let su = flamelet::setup(&sec, base)?;
            let from = prev
                .as_ref()
                .map(|(st, a0, w0)| st.scaled(k, *a0, a, *w0, sec.width));
            // from the first state (a scaled neighbour converges slower:
            // the flame's distance from the stagnation plane does not scale
            // with the domain exactly); the neighbour if that fails
            let (prof, _, st) = match flamelet::solve(&sec, &su, None) {
                Ok(v) => v,
                Err(e) if from.is_some() => {
                    log(&format!(
                        "phi {phi} Ka {ka}: from the first state failed ({e:#}), again from \
                         the higher Ka"
                    ));
                    flamelet::solve(&sec, &su, from.as_ref())?
                }
                Err(e) => return Err(e),
            };
            let res = flamelet::result(&sec, &su, prof.clone(), [0; 4], 0.0);
            log(&format!(
                "flamelet phi {phi:.3} Ka {ka}: a {a:.1} 1/s, width {:.1} mm, {} points, \
                 consumption speed {}, T max {:.1} K",
                sec.width * 1e3,
                res.points,
                res.consumption_speed
                    .map_or("-".into(), |v| format!("{v:.5} m/s")),
                res.max_temperature
            ));
            rows.push(FlameletRow {
                equivalence_ratio: phi,
                mixture_fraction: zf[i],
                strain_rate: a,
                karlovitz: ka,
                thickness: None,
                speed: res.consumption_speed,
                max_temperature: res.max_temperature,
                points: res.points,
                fgm_speed: None,
                burner_flux_ratio: None,
            });
            let fr = fresh[i].as_ref().expect("fresh mixture");
            curves[ia][i] = Some(premixed_curve(&prof, w, m, fr));
            prev = Some((st, a, sec.width));
        }
    }
    // the heat-loss levels (stage F1): burner-stabilised flames of each
    // fresh mixture at fractions of its free mass flux ρ_u S_L, each from
    // the one of the next higher flux
    let ratios: Vec<f64> = if t.heat_loss.is_empty() {
        vec![]
    } else if t.burner_flux_ratios.is_empty() {
        vec![0.7, 0.45, 0.3, 0.2, 0.12, 0.07]
    } else {
        t.burner_flux_ratios.clone()
    };
    let mut burners: Vec<Vec<Option<Curve>>> = ratios
        .iter()
        .map(|_| (0..nf).map(|_| None).collect())
        .collect();
    for i in 0..nf {
        let phi = phis[i];
        let fr = fresh[i].as_ref().expect("fresh mixture");
        let mix = ks::mixture_with(&m.data, wilke, &fr.y, fr.t);
        let rho_u = t.pressure * mix.molar_mass / (ks::R * fr.t);
        let mut prev: Option<flamelet::Start> = None;
        for (j, &f) in ratios.iter().enumerate() {
            let mut sec = flame_section(t, FlameKind::Burner);
            sec.equivalence_ratio = Some(phi);
            sec.temperature = Some(fr.t);
            sec.mass_flux = Some(f * rho_u * sl[i]);
            let su = flamelet::setup(&sec, base)?;
            let (prof, _, st) = match flamelet::solve(&sec, &su, prev.as_ref()) {
                Ok(v) => v,
                Err(e) if prev.is_some() => {
                    log(&format!(
                        "phi {phi} burner {f}: from the higher flux failed ({e:#}), again \
                         from the start"
                    ));
                    flamelet::solve(&sec, &su, None)?
                }
                Err(e) => return Err(e),
            };
            let res = flamelet::result(&sec, &su, prof.clone(), [0; 4], 0.0);
            log(&format!(
                "flamelet phi {phi:.3} burner {f} rho_u S_L: {} points, T max {:.1} K",
                res.points, res.max_temperature
            ));
            rows.push(FlameletRow {
                equivalence_ratio: phi,
                mixture_fraction: zf[i],
                strain_rate: 0.0,
                karlovitz: 0.0,
                thickness: None,
                speed: None,
                max_temperature: res.max_temperature,
                points: res.points,
                fgm_speed: None,
                burner_flux_ratio: Some(f),
            });
            burners[j][i] = Some(premixed_curve(&prof, w, m, fr));
            prev = Some(st);
        }
    }
    // the Z axis: oxidiser, the lean end, the flamelets, the rich end, fuel
    let ne = t.end_points;
    let mut zaxis = vec![0.0];
    for i in 1..=ne {
        zaxis.push(zf[0] * i as f64 / (ne + 1) as f64);
    }
    zaxis.extend(zf.iter().copied());
    for i in 1..=ne {
        // geometric towards the fuel
        let r = i as f64 / (ne + 1) as f64;
        zaxis.push(zf[nf - 1] + (1.0 - zf[nf - 1]) * r * r);
    }
    zaxis.push(1.0);
    let ox_raw = stream_raw(m, ox, wilke);
    let fu_raw = stream_raw(m, fuel, wilke);
    let c_ox = progress_of(w, &ox.y);
    let c_fu = progress_of(w, &fuel.y);
    let nz = zaxis.len();
    let nc = cgrid.len();
    let mut lam = vec![vec![vec![vec![0.0; nvar]; na]; nc]; nz];
    let mut cu = vec![0.0; nz];
    let mut cb = vec![vec![0.0; na]; nz];
    let ends = ZEnds {
        ox,
        fuel,
        ox_raw: &ox_raw,
        fu_raw: &fu_raw,
        c_ox,
        c_fu,
    };
    for ia in 0..na {
        let cur = |i: usize| curves[ia][i].as_ref().expect("curve");
        let (nodes, c_u, c_b) = z_nodes(
            m,
            wilke,
            t.pressure,
            &ends,
            &zaxis,
            &zf,
            cgrid,
            &cur,
            &|i| (cur(i).c0(), cur(i).c1()),
        );
        for (iz, row) in nodes.into_iter().enumerate() {
            for (ic, node) in row.into_iter().enumerate() {
                lam[iz][ic][ia] = node;
            }
            if ia == 0 {
                cu[iz] = c_u[iz];
            }
            cb[iz][ia] = c_b[iz];
        }
    }
    // the burner flames at the progress of the adiabatic ones
    let adiabatic = |i: usize| {
        let c = curves[0][i].as_ref().expect("curve");
        (c.c0(), c.c1())
    };
    let cooled: Vec<Vec<Vec<Vec<f64>>>> = burners
        .iter()
        .map(|bj| {
            let cur = |i: usize| bj[i].as_ref().expect("burner curve");
            z_nodes(
                m, wilke, t.pressure, &ends, &zaxis, &zf, cgrid, &cur, &adiabatic,
            )
            .0
        })
        .collect();
    // S_L and δ_L over Z: linear between the flamelets, held outside
    let along = |v: &[f64]| -> Vec<f64> {
        zaxis
            .iter()
            .map(|&z| {
                if z <= zf[0] {
                    v[0]
                } else if z >= zf[nf - 1] {
                    v[nf - 1]
                } else {
                    let i = zf.iter().position(|&q| q >= z).unwrap_or(nf - 1).max(1);
                    let wz = (z - zf[i - 1]) / (zf[i] - zf[i - 1]);
                    v[i - 1] + wz * (v[i] - v[i - 1])
                }
            })
            .collect()
    };
    let (slz, dlz) = (along(&sl), along(&dl));
    Ok(Laminar {
        zaxis,
        aaxis,
        lam,
        cu,
        cb,
        sl: slz,
        dl: dlz,
        cooled,
    })
}

/// The laminar table of a diffusion case.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn diffusion(
    t: &TableSection,
    m: &Mechanism,
    wilke: &[f64],
    w: &[f64],
    fuel: &Stream,
    ox: &Stream,
    bil: &Bilger,
    cgrid: &[f64],
    rows: &mut Vec<FlameletRow>,
    base: Option<&std::path::Path>,
    log: Progress,
) -> Result<Laminar> {
    let k = m.len();
    let nvar = V_Y + k;
    let zst = bil.stoichiometric();
    // Z axis: half of the points in [0, 2 Z_st], the rest to 1
    let nzp = t.mixture_fraction_points;
    let half = nzp / 2;
    let zmid = (2.0 * zst).min(0.5);
    let mut zaxis: Vec<f64> = (0..=half).map(|i| zmid * i as f64 / half as f64).collect();
    let rest = nzp - half - 1;
    for i in 1..=rest {
        let r = i as f64 / rest as f64;
        zaxis.push(zmid + (1.0 - zmid) * r * r);
    }
    // flamelets: states at the Z nodes, per strain
    let mut fam: Vec<Vec<Raw>> = Vec::new();
    // the start of the next flamelet: the last one, its strain and width
    let mut start: Option<(flamelet::Start, f64, f64)> = None;
    let a_first = t.strain_rates[0];
    // past the last burning flamelet, up to four bisections (geometric)
    // towards the first strain rate that does not burn: the stable branch
    // ends close to extinction
    let mut next = 0;
    let mut upper: Option<f64> = None;
    let mut bisections = 0;
    loop {
        let a = match (upper, &start) {
            (None, _) => match t.strain_rates.get(next) {
                Some(&a) => {
                    next += 1;
                    a
                }
                None => break,
            },
            (Some(u), Some((_, a0, _))) if bisections < 4 => {
                bisections += 1;
                (a0 * u).sqrt()
            }
            _ => break,
        };
        let mut sec = flame_section(t, FlameKind::CounterflowDiffusion);
        sec.strain_rate = Some(a);
        // the mixing layer thins as a^(-1/2): so does the domain, from
        // `width` at the first strain rate
        sec.width = t.width * (a_first / a).sqrt();
        let su = flamelet::setup(&sec, base)?;
        let from = start
            .as_ref()
            .map(|(st, a0, w0)| st.scaled(k, *a0, a, *w0, sec.width));
        let solved = flamelet::solve(&sec, &su, from.as_ref());
        let (prof, _, st) = match solved {
            Ok(v) => v,
            Err(e) => {
                log(&format!(
                    "strain {a:.1} 1/s: no burning flamelet ({e:#}); the stable branch ends below"
                ));
                upper = Some(a);
                continue;
            }
        };
        let res = flamelet::result(&sec, &su, prof.clone(), [0; 4], 0.0);
        if res.max_temperature < 0.5 * (ox.t + fuel.t) + 200.0 {
            log(&format!(
                "strain {a:.1} 1/s: extinguished (T max {:.0} K)",
                res.max_temperature
            ));
            upper = Some(a);
            continue;
        }
        log(&format!(
            "flamelet a {a:.1} 1/s: {} points, T max {:.1} K, chi_st {:.3e} 1/s",
            res.points,
            res.max_temperature,
            res.stoichiometric_dissipation.unwrap_or(0.0)
        ));
        rows.push(FlameletRow {
            equivalence_ratio: 0.0,
            mixture_fraction: zst,
            strain_rate: a,
            karlovitz: 0.0,
            thickness: None,
            speed: None,
            max_temperature: res.max_temperature,
            points: res.points,
            fgm_speed: None,
            burner_flux_ratio: None,
        });
        // Z along the flame from the fuel (1) to the oxidiser (0), made
        // monotone
        let n = prof.z.len();
        let mut zz: Vec<f64> = prof.mass_fractions.iter().map(|y| bil.of(y)).collect();
        for j in 1..n {
            zz[j] = zz[j].min(zz[j - 1]);
        }
        let mut states = Vec::with_capacity(zaxis.len());
        for &z in &zaxis {
            // the first point where Z falls to z
            let j = (1..n).find(|&j| zz[j] <= z).unwrap_or(n - 1);
            let (a0, b0) = (j - 1, j);
            let wz = if (zz[a0] - zz[b0]).abs() > 1e-300 {
                ((zz[a0] - z) / (zz[a0] - zz[b0])).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let st = |jj: usize| {
                let y = &prof.mass_fractions[jj];
                Raw {
                    y: y.clone(),
                    h: equilibrium::enthalpy(m, y, prof.temperature[jj]),
                    omega: w.iter().zip(&prof.production[jj]).map(|(w, o)| w * o).sum(),
                    diff: prof.conductivity[jj] / prof.cp[jj],
                    heat: prof.heat_release[jj],
                }
            };
            let r = if z >= zz[0] {
                stream_raw(m, fuel, wilke)
            } else if z <= zz[n - 1] {
                stream_raw(m, ox, wilke)
            } else {
                Raw::blend(&st(a0), &st(b0), wz)
            };
            states.push(r);
        }
        fam.push(states);
        start = Some((st, a, sec.width));
    }
    if fam.is_empty() {
        return Err(bad(
            "table.strain_rates",
            "no flamelet burnt: lower the first strain rate",
        ));
    }
    let nz = zaxis.len();
    let nc = cgrid.len();
    let mut lam = vec![vec![vec![vec![0.0; nvar]; 1]; nc]; nz];
    let mut cu = vec![0.0; nz];
    let mut cb = vec![vec![0.0; 1]; nz];
    for (iz, &z) in zaxis.iter().enumerate() {
        let mixing = {
            let s = flamelet::mix(m, ox, fuel, z);
            stream_raw(m, &s, wilke)
        };
        let c_mix = progress_of(w, &mixing.y);
        // the states at this Z, ascending in C: the mixing line first
        let mut list: Vec<(f64, Raw)> = vec![(c_mix, mixing)];
        for f in &fam {
            let c = progress_of(w, &f[iz].y);
            list.push((c, f[iz].clone()));
        }
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
        let c_max = list.last().map_or(c_mix, |v| v.0);
        cu[iz] = c_mix;
        cb[iz][0] = c_max;
        let tg = flamelet::mix(m, ox, fuel, z).t;
        for (ic, &c) in cgrid.iter().enumerate() {
            let target = c_mix + c * (c_max - c_mix);
            let i = list
                .iter()
                .position(|v| v.0 >= target)
                .unwrap_or(list.len() - 1);
            let r = if i == 0 {
                list[0].1.clone()
            } else {
                let (p, q) = (&list[i - 1], &list[i]);
                let wc = if q.0 - p.0 > 1e-300 {
                    ((target - p.0) / (q.0 - p.0)).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                Raw::blend(&p.1, &q.1, wc)
            };
            finish(m, wilke, t.pressure, &r, tg, &mut lam[iz][ic][0]);
        }
    }
    Ok(Laminar {
        zaxis,
        aaxis: vec![0.0],
        lam,
        cu,
        cb,
        sl: vec![],
        dl: vec![],
        cooled: vec![],
    })
}

/// ln Γ(x) (Lanczos, g = 7, n = 9).
fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = G[0];
    let t = x + 7.5;
    for (i, g) in G.iter().enumerate().skip(1) {
        a += g / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// The continued fraction of the incomplete beta function (modified
/// Lentz; Press et al., Numerical Recipes, section 6.4).
fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    const TINY: f64 = 1e-300;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < TINY {
        d = TINY;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..100_000 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = 1.0 + aa / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

/// The regularised incomplete beta function I_x(a, b).
pub fn incomplete_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let lbt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln();
    let bt = lbt.exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * beta_cf(a, b, x) / a
    } else {
        1.0 - bt * beta_cf(b, a, 1.0 - x) / b
    }
}

/// The weights of the nodes `x` of a piecewise-linear function under the
/// β-PDF of mean `mean` and segregation `s`: ∫ f P = Σ_i w_i f(x_i).
pub fn beta_weights(x: &[f64], mean: f64, s: f64) -> Vec<f64> {
    let n = x.len();
    let mut w = vec![0.0; n];
    let hat = |w: &mut Vec<f64>, m: f64| {
        let i = x.iter().position(|&v| v >= m).unwrap_or(n - 1);
        if i == 0 {
            w[0] += 1.0;
        } else {
            let f = (m - x[i - 1]) / (x[i] - x[i - 1]);
            w[i - 1] += 1.0 - f;
            w[i] += f;
        }
    };
    let mean = mean.clamp(0.0, 1.0);
    if s < 1e-5 || mean <= 1e-9 || mean >= 1.0 - 1e-9 {
        hat(&mut w, mean);
        return w;
    }
    if s > 1.0 - 1e-6 {
        w[0] += 1.0 - mean;
        w[n - 1] += mean;
        return w;
    }
    let g = 1.0 / s - 1.0;
    let (a, b) = (mean * g, (1.0 - mean) * g);
    let ab = a / (a + b);
    let mut i0 = vec![0.0; n];
    let mut i1 = vec![0.0; n];
    for (j, &xj) in x.iter().enumerate() {
        i0[j] = incomplete_beta(a, b, xj);
        i1[j] = ab * incomplete_beta(a + 1.0, b, xj);
    }
    for j in 0..n - 1 {
        let h = x[j + 1] - x[j];
        let p = i0[j + 1] - i0[j];
        let q = i1[j + 1] - i1[j];
        // ∫ (x_{j+1} − x)/h P and ∫ (x − x_j)/h P over the interval
        w[j] += (x[j + 1] * p - q) / h;
        w[j + 1] += (q - x[j] * p) / h;
    }
    // the mass outside the axis (an axis that does not reach 0 or 1)
    w[0] += i0[0];
    w[n - 1] += 1.0 - i0[n - 1];
    w
}

/// Integrates the laminar table over the β-PDFs: returns the values in
/// the order [Z̃][S_Z][c̃][S_c][a][var] and the means of C_u and C_b.
#[allow(clippy::too_many_arguments)]
fn integrate(
    lam: &[Vec<Vec<Vec<f64>>>],
    cu: &[f64],
    cb: &[Vec<f64>],
    zaxis: &[f64],
    cgrid: &[f64],
    na: usize,
    nvar: usize,
    rates: &[usize],
    sz: &[f64],
    sc: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (nz, nc, nsz, nsc) = (zaxis.len(), cgrid.len(), sz.len(), sc.len());
    // the Favre forms: 1/ρ and every rate per unit mass (ω̇/ρ, q/ρ, the
    // production and destruction of the transported species)
    let fav = |v: &[f64]| -> Vec<f64> {
        let mut o = v.to_vec();
        let r = v[V_RHO];
        o[V_RHO] = 1.0 / r;
        for &i in rates {
            o[i] = v[i] / r;
        }
        o
    };
    // over c: l1[Z][c̃][S_c][a][var]
    let mut l1 = vec![0.0; nz * nc * nsc * na * nvar];
    let at1 =
        |iz: usize, ic: usize, is: usize, ia: usize| (((iz * nc + ic) * nsc + is) * na + ia) * nvar;
    let cw: Vec<Vec<Vec<f64>>> = (0..nc)
        .map(|ic| {
            (0..nsc)
                .map(|is| beta_weights(cgrid, cgrid[ic], sc[is]))
                .collect()
        })
        .collect();
    for iz in 0..nz {
        for ia in 0..na {
            let f: Vec<Vec<f64>> = (0..nc).map(|ic| fav(&lam[iz][ic][ia])).collect();
            for ic in 0..nc {
                for is in 0..nsc {
                    let o = at1(iz, ic, is, ia);
                    for (j, wj) in cw[ic][is].iter().enumerate() {
                        if *wj == 0.0 {
                            continue;
                        }
                        for v in 0..nvar {
                            l1[o + v] += wj * f[j][v];
                        }
                    }
                }
            }
        }
    }
    let zw: Vec<Vec<Vec<f64>>> = (0..nz)
        .map(|iz| {
            (0..nsz)
                .map(|is| beta_weights(zaxis, zaxis[iz], sz[is]))
                .collect()
        })
        .collect();
    let at = |iz: usize, isz: usize, ic: usize, isc: usize, ia: usize| {
        ((((iz * nsz + isz) * nc + ic) * nsc + isc) * na + ia) * nvar
    };
    let mut out = vec![0.0; nz * nsz * nc * nsc * na * nvar];
    let mut cu_t = vec![0.0; nz * nsz];
    let mut cb_t = vec![0.0; nz * nsz * na];
    for iz in 0..nz {
        for isz in 0..nsz {
            let wz = &zw[iz][isz];
            cu_t[iz * nsz + isz] = wz.iter().zip(cu).map(|(w, c)| w * c).sum();
            for ia in 0..na {
                cb_t[(iz * nsz + isz) * na + ia] = wz.iter().zip(cb).map(|(w, c)| w * c[ia]).sum();
            }
            for ic in 0..nc {
                for isc in 0..nsc {
                    for ia in 0..na {
                        let o = at(iz, isz, ic, isc, ia);
                        for (j, wj) in wz.iter().enumerate() {
                            if *wj == 0.0 {
                                continue;
                            }
                            let src = at1(j, ic, isc, ia);
                            for v in 0..nvar {
                                out[o + v] += wj * l1[src + v];
                            }
                        }
                        // back from the Favre forms
                        let r = 1.0 / out[o + V_RHO];
                        out[o + V_RHO] = r;
                        for &i in rates {
                            out[o + i] *= r;
                        }
                    }
                }
            }
        }
    }
    (out, cu_t, cb_t)
}

/// The cell of `x` on the axis `v` and the weight of the upper node.
fn locate(v: &[f64], x: f64) -> (usize, f64) {
    let n = v.len();
    if n == 1 {
        return (0, 0.0);
    }
    if x <= v[0] {
        return (0, 0.0);
    }
    if x >= v[n - 1] {
        return (n - 2, 1.0);
    }
    // binary search
    let (mut lo, mut hi) = (0, n - 1);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if v[mid] <= x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo, (x - v[lo]) / (v[hi] - v[lo]))
}

/// The coordinates of a lookup.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Point {
    /// Mixture fraction (mean).
    pub z: f64,
    /// Segregation of Z.
    pub sz: f64,
    /// The progress variable C (mean, not normalised).
    pub c: f64,
    /// Segregation of c.
    pub sc: f64,
    /// Karlovitz number a δ_L/S_L of a premixed table (0 otherwise).
    pub ka: f64,
    /// The heat-loss level η of a non-adiabatic table (stage F1; 0:
    /// adiabatic).
    pub eta: f64,
}

impl Table {
    /// The number of variables.
    pub fn nvar(&self) -> usize {
        self.header.variables.len()
    }

    fn axis(&self, i: usize) -> &[f64] {
        &self.header.axes[i].values
    }

    /// The normalised progress c of a point and the C_u, C_b of it.
    pub fn normalised(&self, p: &Point) -> (f64, f64, f64) {
        let (z, sz, a) = (self.axis(0), self.axis(1), self.axis(4));
        let (nsz, na) = (sz.len(), a.len());
        let (iz, wz) = locate(z, p.z);
        let (is, ws) = locate(sz, p.sz);
        let (ia, wa) = locate(a, p.ka);
        let mut cu = 0.0;
        let mut cb = 0.0;
        for (dz, fz) in [(0, 1.0 - wz), (1, wz)] {
            if fz == 0.0 || iz + dz >= z.len() {
                continue;
            }
            for (ds, fs) in [(0, 1.0 - ws), (1, ws)] {
                if fs == 0.0 || is + ds >= nsz {
                    continue;
                }
                let b = (iz + dz) * nsz + is + ds;
                cu += fz * fs * self.header.progress_unburnt[b];
                for (da, fa) in [(0, 1.0 - wa), (1, wa)] {
                    if fa == 0.0 || ia + da >= na {
                        continue;
                    }
                    cb += fz * fs * fa * self.header.progress_burnt[b * na + ia + da];
                }
            }
        }
        let d = cb - cu;
        let c = if d > 1e-12 {
            ((p.c - cu) / d).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (c, cu, cb)
    }

    /// The variables at a point (multilinear in all axes), written to
    /// `out` (`nvar` values); returns the normalised progress.
    pub fn lookup(&self, p: &Point, out: &mut [f64]) -> f64 {
        let (c, _, _) = self.normalised(p);
        self.lookup_normalised(p, c, out);
        c
    }

    /// The heat-loss levels η of the table (`[0]`: adiabatic).
    pub fn heat_loss_axis(&self) -> &[f64] {
        self.axis(5)
    }

    /// The heat-loss level η at which the table's enthalpy at the point
    /// (normalised progress `c`, the point's own η ignored) lies `dh`
    /// (J/kg) from its adiabatic value (stage F1). The enthalpy is linear in
    /// η between the levels (every node loses the share η of its sensible
    /// enthalpy above the floor), so the level is found exactly from the
    /// enthalpies at the levels. Returns η and whether `dh` lay outside the
    /// table (held at the last level for a larger loss, at 0 for a gain).
    pub fn heat_loss_level(&self, p: &Point, c: f64, dh: f64) -> (f64, bool) {
        let e = self.axis(5);
        if e.len() == 1 {
            return (0.0, dh != 0.0);
        }
        let h0 = self.value_normalised(&Point { eta: 0.0, ..*p }, c, V_H);
        if dh >= 0.0 {
            return (0.0, dh > 0.0);
        }
        let mut prev = (0.0, 0.0);
        for &eta in &e[1..] {
            let d = self.value_normalised(&Point { eta, ..*p }, c, V_H) - h0;
            if d <= dh {
                let w = if prev.1 - d > 0.0 {
                    (prev.1 - dh) / (prev.1 - d)
                } else {
                    1.0
                };
                return (prev.0 + w * (eta - prev.0), false);
            }
            prev = (eta, d);
        }
        (prev.0, true)
    }

    /// One variable of [`Table::lookup_normalised`].
    pub fn value_normalised(&self, p: &Point, c: f64, var: usize) -> f64 {
        let mut v = 0.0;
        self.corners(p, c, |o, f| v += f * self.data[o + var]);
        v
    }

    /// [`Table::lookup`] with the normalised progress `c` given.
    pub fn lookup_normalised(&self, p: &Point, c: f64, out: &mut [f64]) {
        let nvar = self.nvar();
        for v in out.iter_mut().take(nvar) {
            *v = 0.0;
        }
        self.corners(p, c, |o, f| {
            for v in 0..nvar {
                out[v] += f * self.data[o + v];
            }
        });
    }

    /// Calls `add(offset, weight)` for every corner of the cell of the
    /// point with a weight > 0 (multilinear in the six axes).
    fn corners(&self, p: &Point, c: f64, mut add: impl FnMut(usize, f64)) {
        let nvar = self.nvar();
        let ax: [&[f64]; 6] = [
            self.axis(0),
            self.axis(1),
            self.axis(2),
            self.axis(3),
            self.axis(4),
            self.axis(5),
        ];
        let x = [p.z, p.sz, c, p.sc, p.ka, p.eta];
        let mut cell = [(0usize, 0.0f64); 6];
        for d in 0..6 {
            cell[d] = locate(ax[d], x[d]);
        }
        let len = [
            ax[0].len(),
            ax[1].len(),
            ax[2].len(),
            ax[3].len(),
            ax[4].len(),
            ax[5].len(),
        ];
        for corner in 0..64usize {
            let mut f = 1.0;
            let mut idx = 0usize;
            let mut skip = false;
            for d in 0..6 {
                let up = (corner >> d) & 1;
                let (i, w) = cell[d];
                let wd = if up == 1 { w } else { 1.0 - w };
                if wd == 0.0 {
                    skip = true;
                    break;
                }
                if i + up >= len[d] {
                    skip = true;
                    break;
                }
                f *= wd;
                idx = idx * len[d] + i + up;
            }
            if skip || f == 0.0 {
                continue;
            }
            add(idx * nvar, f);
        }
    }

    /// Writes the table to `<path>.json` and `<path>.bin`; `path` is
    /// the header file (ending in `.json`).
    pub fn write(&mut self, path: &std::path::Path) -> Result<std::path::PathBuf> {
        let bin = path.with_extension("bin");
        self.header.data = bin
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_default();
        if let Some(d) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(d).map_err(|e| anyhow::anyhow!("{}: {e}", d.display()))?;
        }
        let json = serde_json::to_string_pretty(&self.header)?;
        std::fs::write(path, json).map_err(|e| anyhow::anyhow!("{}: {e}", path.display()))?;
        let mut bytes = Vec::with_capacity(self.data.len() * 8);
        for v in &self.data {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        std::fs::write(&bin, bytes).map_err(|e| anyhow::anyhow!("{}: {e}", bin.display()))?;
        Ok(bin)
    }

    /// Reads a table from its header file.
    pub fn load(path: &std::path::Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| bad("chemistry.table", format!("{}: {e}", path.display())))?;
        let header: Header = serde_json::from_str(&text)
            .map_err(|e| bad("chemistry.table", format!("{}: {e}", path.display())))?;
        let mut header = header;
        if header.format != "foehncraft.flamelet-table" || !(1..=2).contains(&header.version) {
            return Err(bad(
                "chemistry.table",
                format!("{}: not a flamelet table of version 1 or 2", path.display()),
            ));
        }
        // a table of version 1 (stage H2 to H5) has no heat-loss axis: its
        // values are those of a single level η = 0
        if header.version == 1 && header.axes.len() == 5 {
            header.axes.push(Axis {
                name: "heat_loss".into(),
                values: vec![0.0],
            });
        }
        if header.axes.len() != 6 || header.axes.iter().any(|a| a.values.is_empty()) {
            return Err(bad("chemistry.table", "a table needs six axes"));
        }
        let count = header
            .axes
            .iter()
            .try_fold(header.variables.len(), |acc, a| {
                acc.checked_mul(a.values.len())
            })
            .ok_or_else(|| bad("chemistry.table", "the table is too large"))?;
        let bin = path.with_file_name(&header.data);
        let bytes = std::fs::read(&bin)
            .map_err(|e| bad("chemistry.table", format!("{}: {e}", bin.display())))?;
        if bytes.len() != count.saturating_mul(8) {
            return Err(bad(
                "chemistry.table",
                format!(
                    "{}: {} bytes, the header declares {} values",
                    bin.display(),
                    bytes.len(),
                    count
                ),
            ));
        }
        let (nz, nsz, na) = (
            header.axes[0].values.len(),
            header.axes[1].values.len(),
            header.axes[4].values.len(),
        );
        if header.progress_unburnt.len() != nz * nsz || header.progress_burnt.len() != nz * nsz * na
        {
            return Err(bad(
                "chemistry.table",
                "the progress bounds do not match the axes",
            ));
        }
        let data: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
            .collect();
        Ok(Self { header, data })
    }
}

/// A built table and its checks.
#[derive(Debug, Clone)]
pub struct TableRun {
    /// The table.
    pub table: Table,
    /// The largest relative difference of the FGM flame speeds from the
    /// detailed ones (premixed tables).
    pub fgm_error: Option<f64>,
    /// The bands of `[table.check]` not met.
    pub failures: Vec<String>,
    /// Wall time (s).
    pub seconds: f64,
}

/// Builds the table of `case`, runs the flame of C alone at every free
/// flamelet of a premixed table and checks the bands.
pub fn run(case: &TableCase, base: Option<&std::path::Path>, log: Progress) -> Result<TableRun> {
    let started = std::time::Instant::now();
    let (mut table, starts) = build_with_starts(case, base, &mut *log)?;
    let mut fgm_error: Option<f64> = None;
    if case.table.kind == TableKind::Premixed {
        let rows = table.header.flamelets.clone();
        for (i, r) in rows.iter().enumerate() {
            if r.strain_rate != 0.0 {
                continue;
            }
            let Some(sl) = r.speed else { continue };
            let Some(st) = starts
                .iter()
                .find(|s| s.mixture_fraction == r.mixture_fraction)
            else {
                continue;
            };
            let s = match fgm_flame_from(&table, st) {
                Ok(s) => s,
                Err(e) => {
                    log(&format!(
                        "flame of C alone at phi {:.3}: {e:#}",
                        r.equivalence_ratio
                    ));
                    fgm_error = Some(f64::INFINITY);
                    continue;
                }
            };
            let e = (s - sl).abs() / sl;
            log(&format!(
                "flame of C alone at phi {:.3}: {s:.5} m/s, detailed {sl:.5} m/s ({:+.2} %)",
                r.equivalence_ratio,
                100.0 * (s - sl) / sl
            ));
            table.header.flamelets[i].fgm_speed = Some(s);
            fgm_error = Some(fgm_error.map_or(e, |v: f64| v.max(e)));
        }
    }
    let mut failures = Vec::new();
    if let Some(band) = case.table.check.as_ref().and_then(|c| c.fgm_flame_speed) {
        match fgm_error {
            Some(e) if e <= band => {}
            Some(e) => failures.push(format!(
                "flame speed of C alone differs by {:.2} % (band {:.2} %)",
                100.0 * e,
                100.0 * band
            )),
            None => failures.push("no flame of C alone (not a premixed table)".into()),
        }
    }
    Ok(TableRun {
        table,
        fgm_error,
        failures,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// The start of a flame of C alone: a detailed flamelet's grid, its C
/// and its mass flux.
#[derive(Debug, Clone)]
pub struct FgmStart {
    /// The mixture fraction of the flamelet.
    pub mixture_fraction: f64,
    /// Its grid (m).
    pub grid: Vec<f64>,
    /// Its C per point.
    pub progress: Vec<f64>,
    /// Its mass flux ρ_u S_L (kg/(m² s)).
    pub mass_flux: f64,
}

/// A freely propagating flame of the progress variable alone with a
/// laminar table at the mixture fraction `z` (FGM in one dimension):
/// U dC/dz = d/dz(ρD_C dC/dz) + ω̇_C(C) with U = ρ_u S_L the eigenvalue,
/// solved as the detailed flamelets (`super::oned`) from a ramp about
/// twenty diffusion lengths wide moving at `speed_guess` (m/s). Returns
/// S_L.
pub fn fgm_flame(tab: &Table, z: f64, width: f64, speed_guess: f64) -> Result<f64> {
    let p0 = Point {
        z,
        ..Point::default()
    };
    let (_, cu, cb) = tab.normalised(&p0);
    let mut b = vec![0.0; tab.nvar()];
    tab.lookup_normalised(&p0, 0.0, &mut b);
    let rho_u = b[V_RHO];
    let sg = speed_guess.max(1e-3);
    let delta = (20.0 * b[V_DIFF] / (rho_u * sg)).clamp(0.01 * width, 0.2 * width);
    let (z1, z2) = (0.3 * width, 0.3 * width + delta);
    let mut grid: Vec<f64> = (0..30).map(|j| width * j as f64 / 29.0).collect();
    grid.extend((0..=10).map(|i| z1 + (z2 - z1) * i as f64 / 10.0));
    grid.sort_by(f64::total_cmp);
    grid.dedup_by(|a, b| (*a - *b).abs() < 1e-12 * width);
    let progress = grid
        .iter()
        .map(|&zz| cu + ((zz - z1) / (z2 - z1)).clamp(0.0, 1.0) * (cb - cu))
        .collect();
    fgm_flame_from(
        tab,
        &FgmStart {
            mixture_fraction: z,
            grid,
            progress,
            mass_flux: rho_u * sg,
        },
    )
}

/// [`fgm_flame`] started from a profile, such as the detailed flamelet's.
pub fn fgm_flame_from(tab: &Table, start: &FgmStart) -> Result<f64> {
    struct Fgm<'t> {
        tab: &'t Table,
        z: f64,
        c_in: f64,
        fix: (f64, f64),
        jfix: usize,
        central: bool,
        cap: Vec<f64>,
        buf: Vec<f64>,
    }
    impl Fgm<'_> {
        fn state(&mut self, c: f64) -> (f64, f64, f64) {
            let p = Point {
                z: self.z,
                c,
                ..Point::default()
            };
            let mut b = std::mem::take(&mut self.buf);
            self.tab.lookup(&p, &mut b);
            let r = (b[V_RHO], b[V_DIFF], b[V_OMEGA]);
            self.buf = b;
            r
        }
    }
    impl Problem for Fgm<'_> {
        fn nv(&self) -> usize {
            2
        }
        fn residual(&mut self, z: &[f64], x: &[f64], f: &mut [f64]) {
            let n = z.len();
            self.cap = vec![0.0; 2 * n];
            let mut rho = vec![0.0; n];
            let mut om = vec![0.0; n];
            for j in 0..n {
                let (r, _, o) = self.state(x[2 * j + 1]);
                rho[j] = r;
                om[j] = o;
            }
            let g: Vec<f64> = (0..n - 1)
                .map(|j| self.state(0.5 * (x[2 * j + 1] + x[2 * j + 3])).1)
                .collect();
            let flux = |j: usize| -g[j] * (x[2 * j + 3] - x[2 * j + 1]) / (z[j + 1] - z[j]);
            for j in 0..n {
                let (u, c) = (x[2 * j], x[2 * j + 1]);
                f[2 * j] = if j < self.jfix {
                    u - x[2 * j + 2]
                } else if j == self.jfix {
                    c - self.fix.1
                } else {
                    u - x[2 * j - 2]
                };
                if j == 0 {
                    f[1] = u * self.c_in - (u * c + flux(0));
                    continue;
                }
                if j + 1 == n {
                    f[2 * j + 1] = c - x[2 * j - 1];
                    continue;
                }
                let dz = 0.5 * (z[j + 1] - z[j - 1]);
                // conservative cell form: face mass fluxes are U
                let (dp, dm) = (x[2 * j + 3] - c, c - x[2 * j - 1]);
                let conv = if self.central {
                    0.5 * u * (dp + dm) / dz
                } else {
                    u * dm / dz
                };
                f[2 * j + 1] = -conv - (flux(j) - flux(j - 1)) / dz + om[j];
                self.cap[2 * j + 1] = rho[j];
            }
        }
        fn capacity(&self, j: usize, v: usize) -> f64 {
            self.cap[2 * j + v]
        }
        fn atol(&self, v: usize) -> f64 {
            if v == 0 { 1e-9 } else { 1e-10 }
        }
        fn bounds(&self, v: usize) -> (f64, f64) {
            if v == 0 { (0.0, 1e20) } else { (-1e-3, 2.0) }
        }
        fn refine_components(&self) -> Vec<usize> {
            vec![1]
        }
        fn grid_changed(&mut self, z: &[f64]) {
            self.jfix = z
                .iter()
                .enumerate()
                .min_by(|a, b| {
                    (a.1 - self.fix.0)
                        .abs()
                        .total_cmp(&(b.1 - self.fix.0).abs())
                })
                .map_or(0, |p| p.0);
        }
        fn set_central(&mut self, on: bool) {
            self.central = on;
        }
        fn central(&self) -> bool {
            self.central
        }
    }
    let z = start.mixture_fraction;
    let p0 = Point {
        z,
        ..Point::default()
    };
    let (_, cu, cb) = tab.normalised(&p0);
    let mut b = vec![0.0; tab.nvar()];
    tab.lookup_normalised(&p0, 0.0, &mut b);
    let rho_u = b[V_RHO];
    let n = start.grid.len();
    if n < 3 || start.progress.len() != n {
        return Err(bad(
            "table",
            "the start of a flame of C alone needs ≥ 3 points",
        ));
    }
    // the fixed point: where the start crosses 30 % of the progress
    let target = cu + 0.3 * (cb - cu);
    let jf = (0..n)
        .find(|&j| start.progress[j] >= target)
        .unwrap_or(n / 2);
    let fix = (start.grid[jf], start.progress[jf]);
    let x: Vec<f64> = start
        .progress
        .iter()
        .flat_map(|&c| [start.mass_flux, c])
        .collect();
    let mut prob = Fgm {
        tab,
        z,
        c_in: cu,
        fix,
        jfix: 0,
        central: false,
        cap: vec![],
        buf: vec![0.0; tab.nvar()],
    };
    prob.grid_changed(&start.grid);
    let set = oned::Settings {
        max_points: 2000,
        ..oned::Settings::default()
    };
    // central differences from the start: first-order upwind adds a
    // numerical diffusion U Δz/2 that, with the steep source of C out of
    // the fresh mixture, carries spurious fast fronts
    let grid = start.grid.clone();
    let mut sol = oned::Solver::new(&mut prob, grid.clone(), x.clone(), set);
    sol.set_central(true);
    if sol.solve().is_ok() {
        return Ok(sol.x[0] / rho_u);
    }
    drop(sol);
    prob.grid_changed(&grid);
    let mut sol = oned::Solver::new(&mut prob, grid, x, set);
    sol.solve().map_err(|e| {
        bad(
            "table",
            format!("the flame of C alone did not converge: {e}"),
        )
    })?;
    sol.set_central(true);
    sol.solve().map_err(|e| {
        bad(
            "table",
            format!("the flame of C alone did not converge: {e}"),
        )
    })?;
    Ok(sol.x[0] / rho_u)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The β-PDF weights sum to one and keep the mean on any axis; the
    /// limits are a peak and two peaks.
    #[test]
    fn beta_weights_keep_mass_and_mean() {
        let x: Vec<f64> = (0..41).map(|i| (i as f64 / 40.0).powi(2)).collect();
        for &(m, s) in &[(0.3, 0.0), (0.3, 0.1), (0.05, 0.5), (0.7, 0.99), (0.5, 1.0)] {
            let w = beta_weights(&x, m, s);
            let sum: f64 = w.iter().sum();
            let mean: f64 = w.iter().zip(&x).map(|(w, x)| w * x).sum();
            assert!((sum - 1.0).abs() < 1e-10, "{m} {s}: sum {sum}");
            assert!((mean - m).abs() < 1e-8, "{m} {s}: mean {mean}");
        }
        // the variance of the PDF is S m (1 − m) for a fine axis
        let x: Vec<f64> = (0..2001).map(|i| i as f64 / 2000.0).collect();
        let (m, s) = (0.3, 0.2);
        let w = beta_weights(&x, m, s);
        let var: f64 = w.iter().zip(&x).map(|(w, x)| w * (x - m) * (x - m)).sum();
        assert!((var - s * m * (1.0 - m)).abs() < 1e-5, "variance {var}");
        let two = beta_weights(&x, 0.25, 1.0);
        assert!((two[0] - 0.75).abs() < 1e-12 && (two[2000] - 0.25).abs() < 1e-12);
    }

    /// The incomplete beta function against closed forms.
    #[test]
    fn incomplete_beta_matches_closed_forms() {
        // I_x(1, b) = 1 − (1 − x)^b, I_x(a, 1) = x^a
        for &x in &[0.1, 0.5, 0.9] {
            assert!((incomplete_beta(1.0, 3.0, x) - (1.0 - (1.0 - x).powi(3))).abs() < 1e-12);
            assert!((incomplete_beta(2.5, 1.0, x) - x.powf(2.5)).abs() < 1e-12);
        }
        assert!((incomplete_beta(4.0, 4.0, 0.5) - 0.5).abs() < 1e-12);
    }

    /// A table whose two variables are multilinear in (Z, S_Z, c, S_c, Ka)
    /// on uneven axes, with C_u = 0.1 Z and C_b = 0.2 + 0.1 Ka.
    fn linear_table() -> Table {
        let axes = [
            ("mixture_fraction", vec![0.0, 0.3, 1.0]),
            ("mixture_fraction_segregation", vec![0.0, 0.5]),
            ("progress", vec![0.0, 0.4, 1.0]),
            ("progress_segregation", vec![0.0]),
            ("karlovitz", vec![0.0, 2.0]),
            ("heat_loss", vec![0.0]),
        ];
        let f = |x: [f64; 5]| {
            [
                1.0 + 2.0 * x[0] + 3.0 * x[1] + 4.0 * x[2] + 5.0 * x[4] + x[0] * x[2],
                x[0] * x[2] * x[4],
            ]
        };
        let mut data = Vec::new();
        for &z in &axes[0].1 {
            for &sz in &axes[1].1 {
                for &c in &axes[2].1 {
                    for &sc in &axes[3].1 {
                        for &ka in &axes[4].1 {
                            data.extend(f([z, sz, c, sc, ka]));
                        }
                    }
                }
            }
        }
        let (nz, ns) = (axes[0].1.len(), axes[1].1.len());
        let mut cu = Vec::new();
        let mut cb = Vec::new();
        for &z in &axes[0].1 {
            for _ in 0..ns {
                cu.push(0.1 * z);
                for &ka in &axes[4].1 {
                    cb.push(0.2 + 0.1 * ka);
                }
            }
        }
        assert_eq!(cu.len(), nz * ns);
        Table {
            header: Header {
                format: "foehncraft.flamelet-table".into(),
                version: 1,
                kind: TableKind::Premixed,
                mechanism: "test".into(),
                species: vec![],
                pressure: 101325.0,
                fuel: (vec![], 300.0),
                oxidiser: (vec![], 300.0),
                progress_weights: vec![],
                stoichiometric_mixture_fraction: 0.3,
                axes: axes
                    .iter()
                    .map(|(n, v)| Axis {
                        name: (*n).into(),
                        values: v.clone(),
                    })
                    .collect(),
                variables: vec!["a".into(), "b".into()],
                progress_unburnt: cu,
                progress_burnt: cb,
                flamelets: vec![],
                laminar_speed: vec![],
                laminar_thickness: vec![],
                floor_temperature: None,
                data: String::new(),
            },
            data,
        }
    }

    /// The heat-loss level is found exactly where the enthalpy is linear in
    /// η between the levels, held at the last level beyond it and at 0 for
    /// a gain; a table without levels reads η = 0.
    #[test]
    fn heat_loss_level_inverts_the_enthalpy() {
        let mut t = linear_table();
        let nvar = V_Y;
        t.header.variables = (0..nvar).map(|i| format!("v{i}")).collect();
        let levels = vec![0.0, 0.3, 1.0];
        let span = |z: f64, c: f64| 1.0e6 * (1.0 + z + c);
        let ax: Vec<Vec<f64>> = t.header.axes.iter().map(|a| a.values.clone()).collect();
        let mut data = Vec::new();
        for &z in &ax[0] {
            for _ in &ax[1] {
                for &c in &ax[2] {
                    for _ in &ax[3] {
                        for _ in &ax[4] {
                            for &e in &levels {
                                let mut v = vec![0.0; nvar];
                                v[V_H] = 2.0e6 - e * span(z, c);
                                v[V_T] = 2000.0 - 1500.0 * e;
                                data.extend(v);
                            }
                        }
                    }
                }
            }
        }
        t.data = data;
        t.header.axes[5].values = levels;
        let p = Point {
            z: 0.3,
            c: 0.0,
            ..Point::default()
        };
        let cn = 0.4;
        // a loss of 0.2 of the span lies inside the first interval
        let (eta, out) = t.heat_loss_level(&p, cn, -0.2 * span(0.3, 0.4));
        assert!((eta - 0.2).abs() < 1e-12 && !out, "eta {eta}");
        let (eta, out) = t.heat_loss_level(&p, cn, -0.65 * span(0.3, 0.4));
        assert!((eta - 0.65).abs() < 1e-12 && !out, "eta {eta}");
        let tt = t.value_normalised(&Point { eta, ..p }, cn, V_T);
        assert!((tt - (2000.0 - 1500.0 * 0.65)).abs() < 1e-9);
        assert_eq!(
            t.heat_loss_level(&p, cn, -2.0 * span(0.3, 0.4)),
            (1.0, true)
        );
        assert_eq!(t.heat_loss_level(&p, cn, 10.0), (0.0, true));
        assert_eq!(t.heat_loss_level(&p, cn, 0.0), (0.0, false));
        let t1 = linear_table();
        assert_eq!(t1.heat_loss_level(&p, cn, -5.0), (0.0, true));
    }

    /// The lookup is exact for multilinear data, normalises C between the
    /// interpolated bounds and holds the values outside the axes.
    /// The heat-loss levels: level 0 is the node bit for bit, a burner
    /// flamelet's state sits at its own level, between the two the sources
    /// are linear in η, past the coolest state they fade to zero at η = 1
    /// with the composition frozen, and the temperature follows the
    /// enthalpy down to the floor.
    #[test]
    fn heat_loss_levels_blend_burner_states_and_fade() {
        let m = Mechanism::load("konnov-h2", None).unwrap();
        let k = m.len();
        let mut wilke = vec![0.0; k * k];
        ks::wilke_pairs(&m.data, &mut wilke);
        let mut y = vec![0.0; k];
        y[m.index("H2O").unwrap()] = 0.12;
        y[m.index("O2").unwrap()] = 0.11;
        y[m.index("N2").unwrap()] = 0.77;
        let node = |t: f64, omega: f64| {
            let mix = ks::mixture_with(&m.data, &wilke, &y, t);
            let mut v = vec![0.0; V_Y + k];
            v[V_T] = t;
            v[V_W] = mix.molar_mass;
            v[V_RHO] = 101_325.0 * mix.molar_mass / (ks::R * t);
            v[V_CP] = mix.cp;
            v[V_MU] = mix.viscosity;
            v[V_LAMBDA] = mix.conductivity;
            v[V_OMEGA] = omega;
            v[V_DIFF] = mix.conductivity / mix.cp;
            v[V_HEAT] = 1e7 * omega;
            v[V_H] = equilibrium::enthalpy(&m, &y, t);
            v[V_Y..].copy_from_slice(&y);
            v
        };
        let (hot, cold) = (node(1600.0, 100.0), node(1300.0, 40.0));
        let t_floor = 300.0;
        let span = hot[V_H] - equilibrium::enthalpy(&m, &y, t_floor);
        let ec = (hot[V_H] - cold[V_H]) / span;
        let levels = [0.0, 0.5 * ec, ec, 0.5 * (1.0 + ec), 1.0];
        let lam = vec![vec![vec![hot.clone()]]];
        let cooled = vec![vec![vec![cold.clone()]]];
        let out = heat_loss_levels(&lam, &cooled, &m, &wilke, 101_325.0, &levels, t_floor, 0);
        let v = &out[0][0];
        assert_eq!(v.len(), levels.len());
        assert_eq!(v[0], hot);
        let near = |a: f64, b: f64, tol: f64| (a - b).abs() <= tol * b.abs().max(1.0);
        assert!(near(v[1][V_OMEGA], 70.0, 1e-12), "{}", v[1][V_OMEGA]);
        assert!(near(v[2][V_OMEGA], 40.0, 1e-12));
        assert!((v[2][V_T] - 1300.0).abs() < 1e-3, "{}", v[2][V_T]);
        assert!(near(v[3][V_OMEGA], 20.0, 1e-12), "{}", v[3][V_OMEGA]);
        assert!(near(v[3][V_HEAT], 2e8, 1e-12));
        assert_eq!(v[4][V_OMEGA], 0.0);
        assert_eq!(v[4][V_HEAT], 0.0);
        assert!((v[4][V_T] - t_floor).abs() < 1e-3, "{}", v[4][V_T]);
        for (e, s) in levels.iter().zip(v) {
            assert!(near(s[V_H], hot[V_H] - e * span, 1e-12));
        }
        // a burner state of another composition: η = 1 is still the floor
        let mut other = cold.clone();
        let (iw, io) = (V_Y + m.index("H2O").unwrap(), V_Y + m.index("O2").unwrap());
        other[iw] = 0.10;
        other[io] = 0.13;
        other[V_H] = equilibrium::enthalpy(&m, &other[V_Y..], 1300.0);
        let out = heat_loss_levels(
            &lam,
            &[vec![vec![other]]],
            &m,
            &wilke,
            101_325.0,
            &[0.0, 0.5, 1.0],
            t_floor,
            0,
        );
        assert!(
            (out[0][0][2][V_T] - t_floor).abs() < 1e-3,
            "{}",
            out[0][0][2][V_T]
        );
        assert!(out[0][0][2][V_H] < out[0][0][1][V_H]);
        // no burner flames: frozen from the adiabatic node
        let out = heat_loss_levels(&lam, &[], &m, &wilke, 101_325.0, &[0.0, 0.5], t_floor, 0);
        assert!(near(out[0][0][1][V_OMEGA], 50.0, 1e-12));
    }

    /// Burner flamelets belong to premixed tables with heat-loss levels.
    #[test]
    fn heat_loss_keys_are_checked() {
        let base = r#"
            mechanism = "konnov-h2"
            fuel = { H2 = 1.0 }
            oxidiser = { O2 = 0.21, N2 = 0.79 }
            fuel_temperature = 298.0
            oxidiser_temperature = 298.0
            progress_variable = { H2O = 1.0 }
            equivalence_ratios = [0.5, 0.6]
        "#;
        let t =
            |extra: &str| -> TableSection { toml::from_str(&format!("{base}\n{extra}")).unwrap() };
        assert!(validate(&t("heat_loss = [0.0, 0.5, 1.0]")).is_ok());
        assert!(
            validate(&t(
                "heat_loss = [0.0, 0.5, 1.0]\nburner_flux_ratios = [0.5, 0.2]"
            ))
            .is_ok()
        );
        assert!(validate(&t("burner_flux_ratios = [0.5]")).is_err());
        assert!(
            validate(&t(
                "heat_loss = [0.0, 1.0]\nburner_flux_ratios = [0.2, 0.5]"
            ))
            .is_err()
        );
        assert!(validate(&t("heat_loss = [0.0, 1.0]\nburner_flux_ratios = [1.0]")).is_err());
        assert!(validate(&t("heat_loss = [0.1, 1.0]")).is_err());
        assert!(validate(&t("heat_loss = [0.0, 1.0]\nfloor_temperature = 50.0")).is_err());
    }

    #[test]
    fn lookup_is_exact_for_multilinear_data() {
        let t = linear_table();
        let mut out = [0.0; 2];
        for &(z, sz, cn, ka) in &[
            (0.1, 0.2, 0.3, 0.5),
            (0.7, 0.45, 0.9, 1.7),
            (0.3, 0.0, 0.4, 2.0),
        ] {
            let (cu, cb) = (0.1 * z, 0.2 + 0.1 * ka);
            let p = Point {
                z,
                sz,
                c: cu + cn * (cb - cu),
                sc: 0.0,
                ka,
                eta: 0.0,
            };
            let c = t.lookup(&p, &mut out);
            assert!((c - cn).abs() < 1e-12, "c {c} for {cn}");
            let a = 1.0 + 2.0 * z + 3.0 * sz + 4.0 * cn + 5.0 * ka + z * cn;
            assert!((out[0] - a).abs() < 1e-12, "{out:?} for {a}");
            assert!((out[1] - z * cn * ka).abs() < 1e-12);
        }
        // above the burnt bound and outside the axes: the edge values
        let p = Point {
            z: 1.5,
            sz: 0.0,
            c: 5.0,
            sc: 0.0,
            ka: 3.0,
            eta: 0.0,
        };
        assert_eq!(t.lookup(&p, &mut out), 1.0);
        assert!((out[0] - (1.0 + 2.0 + 4.0 + 10.0 + 1.0)).abs() < 1e-12);
    }

    /// A table written and read again is the same table.
    #[test]
    fn table_files_round_trip() {
        let mut t = linear_table();
        let dir = std::env::temp_dir().join(format!("foehn-table-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("temporary folder");
        let path = dir.join("table.json");
        t.write(&path).expect("writes");
        let back = Table::load(&path).expect("reads");
        assert_eq!(back, t);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
