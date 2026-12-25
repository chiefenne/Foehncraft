//! Fog: droplets that nucleate in a supersaturated gas and grow or shrink
//! there (the fog track, part C2; assessment
//! `foehncraft/assessments/spray-fog-nucleation-assessment.md`).
//!
//! The fog is part of the gas mixture: its liquid is a condensed species of
//! `[species]`, `H2O(L)` for water (a dusty gas: mass, c_p and enthalpy, no
//! moles, no transport properties; `data/species-condensed.toml`), and its size
//! spread is carried by the moments μ_k = ∫ r^k n(r) dr (k = 0 … 2N − 1)
//! of the number density n(r) per radius, transported as scalars of the gas
//! (no slip: fog droplets below about 1 µm follow the gas). The moments are
//! closed by an N-node quadrature (QMOM, Wheeler's algorithm;
//! [`foehncraft_kernels::nucleation::quadrature`]).
//!
//! Each time step, before the flow, every cell takes a fog step: classical
//! nucleation (with the Girshick-Chiu correction by default and a factor on
//! the rate) at the critical radius and the growth of each node (Kelvin
//! effect, Fuchs-Sutugin transition regime), integrated over the step with
//! sub-steps that take the gas at most a fifth of the way to saturation
//! (the vapour it loses and the latent heat it gains together), a fiftieth
//! while a burst of nucleation lasts. In a sub-step every node moves along
//! the radius, newborns from the moment of their birth, with the answer of
//! the gas solved exactly; a node that evaporates is gone with its
//! droplets. The changes over the step are the sources of the step: the
//! vapour goes to the liquid species as a reaction H2O → H2O(L), so the
//! gas mass is unchanged, the energy equation gets its heat like that of a
//! reaction (−Σ h_i(T) ω_i, the latent heat; with the mixture's h-form the
//! standard heat of the "reaction", D150 for mixtures), and the first law
//! lists it in the row `reaction heat release` (the standard heat of
//! condensation; `fog.csv` has the latent heat at the cell temperature).
//!
//! The vapour need not be water (fog track C11): n-heptane, n-dodecane,
//! iso-octane, methanol and ammonia take their vapour pressure and surface
//! tension from the liquid library ([`foehncraft_kernels::liquids`],
//! continued below the melting point for supercooled droplets), any other
//! species from `[fog.liquid_properties]` ([`LiquidProperties`]), whose
//! condensed species is made when the case is read ([`attach_liquid`]).
//! With `[chemistry]` the fog step comes first; its sources and those of
//! the reactions then act in the same time step on the same species rows,
//! and the row `reaction heat release` holds the sum of the two heats.
//!
//! The vapour is shared with a spray: the fog takes at most the
//! supersaturated excess ρ (Y_v − Y_v,sat(T)) of the start of the step
//! (and gives back at most its own liquid), so the vapour stays ≥ 0; the
//! spray keeps its own limiter (D253).
//!
//! The transported scalars are scaled so that their values are of order 1
//! for a dense fog: φ_k = μ_k/ρ × 10⁻¹² × (10⁶)^k (numbers in 10¹² per kg,
//! radii in µm).
//!
//! With `[fog.turbulence] model = "beta-pdf"` (fog track C7, D488) the fog
//! carries the mixture fraction ξ of its two streams and its variance, and
//! each cell's fog step averages the nucleation and the activation of
//! nuclei over a presumed β-PDF of ξ ([`foehncraft_kernels::beta_pdf`]),
//! with the state at each ξ on the mixing line through the cell mean
//! (`docs/cases/flow-keys.md`, "Turbulence–nucleation interaction"). The
//! PDF decides how many droplets form; they grow and evaporate at the
//! cell mean (see `pdf_births`). The books are kept as before: the PDF
//! changes the rates of the step, not the way it is booked.
//!
//! With `[fog.coagulation]` and `[fog.drift]` (fog track C8, D513) the
//! droplets merge, settle and deposit on walls ([`crate::fog_drift`]).

// `!(x > 0.0)` is deliberate (a NaN is refused); the moment loops index
// several arrays by the same counter.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use anyhow::{Context, Result};
use foehncraft_kernels::beta_pdf as bp;
use foehncraft_kernels::nucleation as nk;
use foehncraft_kernels::species as ks;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::diag::{self, Diagnostic};

/// Scale of the numbers of the transported moments (per kg).
pub const NUMBER_SCALE: f64 = 1e-12;
/// Scale of the radii of the transported moments (1/m: µm).
pub const RADIUS_SCALE: f64 = 1e6;

/// The nucleation model of `[fog] nucleation`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Nucleation {
    /// Classical theory with the self-consistent correction of Girshick and
    /// Chiu (1990), J_SCC = J_CNT exp(θ)/S (the default).
    #[default]
    SelfConsistent,
    /// Classical theory (Volmer-Weber, Becker-Döring, Zeldovich form).
    Classical,
    /// No nucleation: only fog that enters or starts in the domain grows
    /// or evaporates.
    None,
}

/// The growth law of `[fog] growth` (fog track C10).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Growth {
    /// `droplet-temperature` in the all-speed form (`[energy] density =
    /// "compressible"`) and in a pure vapour, `mason` otherwise (the
    /// default).
    #[default]
    Auto,
    /// Mason (1971): the droplet temperature linearised out of the heat
    /// balance (C1–C9). Exact to first order in S − 1: good for the small
    /// supersaturations of a fog at low Mach.
    Mason,
    /// The droplet temperature solved from the balance of latent heat and
    /// conduction per droplet: Young/Gyarmathy in a pure vapour, Stefan
    /// flow through a carrier gas (C10). For the large supersaturations of
    /// a nozzle (S of 3 to 10), where Mason grows the droplets too fast.
    DropletTemperature,
}

/// `[fog]`: droplets that nucleate and grow in the supersaturated gas.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FogSection {
    /// The vapour species (default `H2O`). Its liquid is known for `H2O`,
    /// `NC7H16` (n-heptane), `NC12H26` (n-dodecane), `IC8H18`
    /// (iso-octane), `CH3OH` (methanol) and `NH3` (ammonia); any other
    /// species needs `[fog.liquid_properties]` (fog track C11).
    #[serde(default = "default_vapour")]
    pub vapour: String,
    /// The condensed species that holds the fog liquid (default: the
    /// vapour with `(L)`, `H2O(L)`; it must be in `[species] names`, not as
    /// the closure species).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid: Option<String>,
    /// The liquid of the vapour by its numbers (`[fog.liquid_properties]`,
    /// fog track C11), for a vapour without a liquid of its own in the
    /// library or in place of that. The solver makes the condensed species
    /// of it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_properties: Option<LiquidProperties>,
    /// Nodes of the quadrature (1 to 3; 2N moments are transported,
    /// default 2).
    #[serde(default = "default_nodes")]
    pub nodes: usize,
    /// `self-consistent` (default), `classical` or `none`.
    #[serde(default)]
    pub nucleation: Nucleation,
    /// Factor on the nucleation rate (default 1; the theory is uncertain by
    /// orders of magnitude, so this is the knob of a calibration).
    #[serde(default = "one")]
    pub factor: f64,
    /// Density of the fog liquid (kg/m³). Default: 998 for water, for a
    /// liquid of the library its density at 25 °C (at the boiling point
    /// where that is colder); for a fog far from there give the density at
    /// its temperature (the nucleation rate depends on it). Required with
    /// `[fog.liquid_properties]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid_density: Option<f64>,
    /// Molecular diffusivity of the moments (m²/s, default 1e-9: Brownian
    /// diffusion is negligible against the turbulent one).
    #[serde(default = "default_diffusivity")]
    pub diffusivity: f64,
    /// Sub-steps of the fog step of a cell at most (default 400).
    #[serde(default = "default_sub_steps")]
    pub max_sub_steps: usize,
    /// Radius above which the droplets of a quadrature node are handed over
    /// to Lagrangian parcels (m; fog track C3, D400). Off by default: all
    /// the fog stays in the gas. Each time step, after the fog step, every
    /// node whose radius exceeds it leaves the fog whole: its moments, and
    /// its liquid as a mass sink of the gas at the gas's own state, go to
    /// one new parcel per cell and node (needs `[spray]` with water, its
    /// vapour `H2O` and `[spray.coupling] mode = "two-way"`; injectors are
    /// not needed).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub handover_radius: Option<f64>,
    /// Populations of condensation nuclei (`[[fog.nuclei]]`, fog track C6):
    /// soluble ones activated after κ-Köhler theory, insoluble ones
    /// (κ = 0) after the heterogeneous rate of Fletcher. Empty: only
    /// homogeneous nucleation.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nuclei: Vec<NucleiSection>,
    /// The fluctuations of the turbulent mixing (`[fog.turbulence]`, fog
    /// track C7, D488): `model = "beta-pdf"` integrates nucleation and the
    /// activation of nuclei over a presumed β-PDF of the two-stream
    /// mixture fraction (the droplets grow at the cell mean); without the
    /// table (or `model = "mean"`) the fog sees the cell mean.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence: Option<FogTurbulence>,
    /// The optics of the fog (`[fog.optics]`, fog track C9, D497): the
    /// table or limit of the droplets' efficiencies for the derived field
    /// `fog-optics` and for the radiation. Without it: the built-in Mie
    /// table of liquid water, and with `[radiation]` the droplets absorb
    /// and scatter in every radiation call.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub optics: Option<FogOptics>,
    /// The growth law of the droplets (C10): `auto` (the default),
    /// `mason` or `droplet-temperature`.
    #[serde(default, skip_serializing_if = "is_auto")]
    pub growth: Growth,
    /// The non-isothermal correction of Kantrowitz (1951) of the
    /// nucleation rate, J/(1 + φ) (C10). Unset: on in a pure vapour (the
    /// mixture has no species but the vapour and the fog liquid), off
    /// with a carrier gas, whose collisions take the heat of the clusters.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub non_isothermal: Option<bool>,
    /// Droplets that meet merge (`[fog.coagulation]`, fog track C8, D513):
    /// by Brownian motion, turbulence and different fall speeds. Without
    /// the table they never meet.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coagulation: Option<crate::fog_drift::FogCoagulation>,
    /// The droplets settle and deposit on walls (`[fog.drift]`, fog track
    /// C8, D513). Without the table they follow the gas and no wall takes
    /// any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drift: Option<crate::fog_drift::FogDrift>,
    /// The sizes of the fog that is in the gas at the start (C8, D513);
    /// their number follows from the fog liquid of `[species] initial`.
    /// Without it that liquid has no droplets.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<DropletSizes>,
    /// The sizes of the fog that enters with the gas of a boundary, by
    /// boundary name (C8, D513); their number follows from the fog liquid
    /// of `[boundary.<name>.species]`.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub boundary: std::collections::BTreeMap<String, DropletSizes>,
}

/// The log-normal size distribution (by number) of a fog that is given
/// (`[fog.initial]`, `[fog.boundary.<name>]`; C8).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DropletSizes {
    /// Median radius (m) of the droplets by number.
    pub median_radius: f64,
    /// Geometric standard deviation of the radii (≥ 1, default 1: one
    /// size).
    #[serde(default = "one")]
    pub spread: f64,
}

impl DropletSizes {
    /// The transported (scaled) moment `k` of droplets of the density
    /// `rho_l` that hold the mass fraction `y` of the gas.
    pub fn moment(&self, k: usize, y: f64, rho_l: f64) -> f64 {
        let s = self.spread.ln();
        let m = |k: f64| self.median_radius.powf(k) * (0.5 * k * k * s * s).exp();
        let number = y / (4.0 / 3.0 * std::f64::consts::PI * rho_l * m(3.0));
        number * m(k as f64) * NUMBER_SCALE * RADIUS_SCALE.powi(k as i32)
    }
}

fn is_auto(g: &Growth) -> bool {
    *g == Growth::Auto
}

/// `[fog.optics] model`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum OpticsModel {
    /// Lorenz–Mie efficiencies of the droplets from a table
    /// (`foehncraft_radiation::mie`; the default).
    #[default]
    Mie,
    /// The limit of large opaque droplets: Q_abs = 1, no scattering (the
    /// diffracted light counts as unscattered), visible Q_ext = 2.
    Geometric,
}

/// `[fog.optics]`: the optics of the fog droplets (C9, D497).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct FogOptics {
    /// `mie` (the default) or `geometric`.
    pub model: OpticsModel,
    /// With `mie`: a Mie table (JSON of the tool `radiation.mie`, format
    /// `foehncraft-mie-table-1`) relative to the case file; empty (the
    /// default): the built-in table of liquid water (Hale & Querry 1973).
    #[serde(skip_serializing_if = "String::is_empty")]
    pub table: String,
    /// With `[radiation]`: the droplets join the radiation (default true):
    /// their Planck-mean absorption adds to the gas's in every call and
    /// they emit at the gas temperature.
    pub radiation: bool,
    /// With `radiation`: the droplets also scatter (default true;
    /// Henyey–Greenstein with their asymmetry factor, on the CPU threads
    /// and on a GPU alike). Off: absorption only.
    pub scattering: bool,
    /// The visibility of clear air (m, default 100 000): the field
    /// `fog_visibility` is 3.912/β of the visible extinction β, at most
    /// this.
    pub clear_visibility: f64,
}

impl Default for FogOptics {
    fn default() -> Self {
        Self {
            model: OpticsModel::Mie,
            table: String::new(),
            radiation: true,
            scattering: true,
            clear_visibility: 1e5,
        }
    }
}

/// The optics of a fog, ready for the cells (C9, D497).
#[derive(Debug, Clone)]
pub struct FogOpticsSetup {
    /// The options.
    pub cfg: FogOptics,
    /// The Mie table (`None`: the geometric limit).
    table: Option<std::sync::Arc<foehncraft_radiation::mie::MieTable>>,
    /// Quadrature nodes and transported moments.
    nodes: usize,
    nm: usize,
    /// Density of the fog liquid (kg/m³) and the field of the liquid
    /// species.
    rho_l: f64,
    liquid_field: String,
}

/// The optics of the fog of one cell.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CellOptics {
    /// Absorption, scattering coefficient (1/m), asymmetry factor, visible
    /// extinction (1/m): see [`foehncraft_radiation::mie::Cloud`].
    pub cloud: foehncraft_radiation::mie::Cloud,
    /// Droplets per m³ (μ₀).
    pub number: f64,
    /// Sauter mean diameter 2 Σ w r³ / Σ w r² of the quadrature (m; 0
    /// without droplets).
    pub d32: f64,
}

impl FogOpticsSetup {
    /// The optics of the fog `f`: reads its Mie table (a broken one ends
    /// in FOG001).
    pub fn of(f: &FogSection) -> Result<Self> {
        let cfg = f.optics.clone().unwrap_or_default();
        if !(cfg.clear_visibility > 0.0 && cfg.clear_visibility.is_finite()) {
            return Err(bad(
                "fog.optics.clear_visibility",
                "[fog.optics] clear_visibility must be > 0 (m)",
            ));
        }
        let table = match cfg.model {
            OpticsModel::Geometric => None,
            // (the built-in table is that of liquid water; C11)
            OpticsModel::Mie if cfg.table.is_empty() && f.vapour != "H2O" => {
                return Err(bad(
                    "fog.optics.table",
                    format!(
                        "[fog.optics] the built-in Mie table is that of liquid water: a fog of \
                         {} needs its own table (tool radiation.mie) or model = \"geometric\"",
                        f.vapour
                    ),
                ));
            }
            OpticsModel::Mie if cfg.table.is_empty() => Some(std::sync::Arc::new(
                foehncraft_radiation::mie::MieTable::water().clone(),
            )),
            OpticsModel::Mie => Some(std::sync::Arc::new(
                foehncraft_radiation::mie::MieTable::read(std::path::Path::new(&cfg.table))
                    .map_err(|e| bad("fog.optics.table", format!("[fog.optics] table: {e:#}")))?,
            )),
        };
        Ok(Self {
            cfg,
            table,
            nodes: f.nodes,
            nm: f.moments(),
            rho_l: f.rho_l(),
            liquid_field: crate::species::field_name(&f.liquid()),
        })
    }

    /// The scalar field of the fog liquid (`Y_H2O(L)`).
    pub fn liquid_field(&self) -> &str {
        &self.liquid_field
    }

    /// Number of transported moments.
    pub fn moments(&self) -> usize {
        self.nm
    }

    /// The optics of a cell with the moments `mu` (per m³, radii in m; the
    /// first [`Self::moments`]) at temperature `t` (K), with the fog liquid
    /// `liquid` (kg/m³, the species field) when it is known: the sizes come
    /// from the quadrature of the moments, the number from the liquid. The
    /// liquid is the conserved quantity of the fog (its species is exact to
    /// round-off), while the moments drift from it where the transport
    /// limits them apart (a few cells at the edges of a fog front, by up to
    /// two decades in the quench duct): without this the drift would show
    /// as a hundredfold absorption there. Without the liquid (or without
    /// μ₃ of a one-node fog in it) the moments alone.
    pub fn cell(&self, mu: &[f64], t: f64, liquid: Option<f64>) -> CellOptics {
        let mut m = [0.0; 2 * nk::MAX_NODES];
        m[..self.nm].copy_from_slice(&mu[..self.nm]);
        let m = realisable(m, self.nm, self.nodes);
        if !(m[0] > 0.0) {
            return CellOptics::default();
        }
        let mut q = nk::quadrature(&m[..self.nm], self.nodes);
        if let Some(l) = liquid {
            let v: f64 = (0..q.n)
                .map(|i| q.w[i] * 4.0 / 3.0 * std::f64::consts::PI * q.r[i].powi(3))
                .sum();
            let lm = v * self.rho_l;
            if !(l > 0.0) {
                return CellOptics::default();
            }
            if lm > 0.0 {
                let f = l / lm;
                for wi in &mut q.w[..q.n] {
                    *wi *= f;
                }
            }
        }
        let (w, r) = (&q.w[..q.n], &q.r[..q.n]);
        let cloud = match &self.table {
            Some(tab) => tab.cloud(w, r, t),
            None => foehncraft_radiation::mie::geometric_cloud(w, r),
        };
        let (s2, s3) = w.iter().zip(r).fold((0.0, 0.0), |(a, b), (&wi, &ri)| {
            (a + wi * ri * ri, b + wi * ri * ri * ri)
        });
        CellOptics {
            cloud,
            number: w.iter().sum(),
            d32: if s2 > 0.0 { 2.0 * s3 / s2 } else { 0.0 },
        }
    }

    /// Koschmieder's visibility (m) of the cell's visible extinction.
    pub fn visibility(&self, o: &CellOptics) -> f64 {
        foehncraft_radiation::mie::visibility(o.cloud.visible, self.cfg.clear_visibility)
    }
}

/// The moments per m³ (radii in m) of cell `c` from the transported fields
/// `phi` (per kg, scaled) and the density `rho`.
pub fn moments_per_volume(phi: &[Vec<f64>], rho: f64, c: usize) -> [f64; 2 * nk::MAX_NODES] {
    let mut mu = [0.0; 2 * nk::MAX_NODES];
    for (k, f) in phi.iter().enumerate().take(2 * nk::MAX_NODES) {
        mu[k] = f[c].max(0.0) * rho / (NUMBER_SCALE * RADIUS_SCALE.powi(k as i32));
    }
    mu
}

/// `[fog.turbulence] model`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum FogTurbulenceModel {
    /// The cell mean of the saturation (no turbulence–nucleation
    /// interaction; the default).
    #[default]
    Mean,
    /// A presumed β-PDF of the two-stream mixture fraction (C7).
    BetaPdf,
}

/// `[fog.turbulence] variance`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum FogVariance {
    /// The balance of production and dissipation, ξ''² = (ν_t/Sc_t)(k/ε)
    /// |∇ξ̃|² (the default; that of the flamelet tables).
    #[default]
    Algebraic,
    /// A transported variance, with the production 2 (ν_t/Sc_t)|∇ξ̃|² and
    /// the dissipation C_d (ε/k) ξ''², C_d = 2.
    Transported,
}

/// `[fog.turbulence]`: the turbulence–nucleation interaction (fog track
/// C7, D488).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FogTurbulence {
    /// `mean` (default) or `beta-pdf`.
    #[serde(default)]
    pub model: FogTurbulenceModel,
    /// The boundaries of stream 1 (mixture fraction 1): the gas that
    /// enters there sets the state of that stream (constant temperature
    /// and mass fractions). Every other boundary with `[boundary.<b>.species]`
    /// carries mixture fraction 0.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stream: Vec<String>,
    /// The boundary whose gas is stream 0 (mixture fraction 0); default:
    /// the start gas of the domain (`[energy] initial`, `[species] initial`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ambient: Option<String>,
    /// `algebraic` (default) or `transported`.
    #[serde(default)]
    pub variance: FogVariance,
    /// Bins of the quadrature of the PDF (8 to 128, default 32).
    #[serde(default = "default_points")]
    pub points: usize,
    /// Molecular diffusivity of the mixture fraction and its variance
    /// (m²/s, default 2e-5, about that of water vapour in air; the
    /// turbulent part comes with the turbulent Schmidt number of
    /// `[species]`).
    #[serde(default = "default_mixing_diffusivity")]
    pub diffusivity: f64,
    /// The mixture fraction at the start (default 0: the start gas is
    /// stream 0).
    #[serde(default)]
    pub initial: f64,
}

fn default_points() -> usize {
    32
}
fn default_mixing_diffusivity() -> f64 {
    2e-5
}

impl Default for FogTurbulence {
    fn default() -> Self {
        Self {
            model: FogTurbulenceModel::default(),
            stream: Vec::new(),
            ambient: None,
            variance: FogVariance::default(),
            points: default_points(),
            diffusivity: default_mixing_diffusivity(),
            initial: 0.0,
        }
    }
}

/// The field of the mixture fraction ξ̃ of the fog's two streams (C7).
pub const MIXTURE_FIELD: &str = "fog_mixture_fraction";
/// The field of its transported variance ξ''² (C7).
pub const VARIANCE_FIELD: &str = "fog_mixture_variance";
/// C_d of the dissipation of the variance (the ratio of the scalar to the
/// turbulence time scale, 2 as in the flamelet tables).
pub const VARIANCE_C_D: f64 = 2.0;

/// Most nuclei populations of a fog.
pub const MAX_NUCLEI: usize = 4;

/// One population of condensation nuclei (`[[fog.nuclei]]`, C6).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NucleiSection {
    /// Name of the population (letters, digits, `_`; in the field names
    /// `fog_nuclei_<name>` and `fog_free_<name>`).
    pub name: String,
    /// Nuclei per kg of gas, at the start and in the gas of every inlet
    /// that gives its species (unless `initial` or `boundary` say
    /// otherwise).
    pub number: f64,
    /// Median dry radius (m) of the log-normal size distribution.
    pub median_radius: f64,
    /// Geometric standard deviation of the dry radii (≥ 1; 1 is one
    /// size; default 1.8).
    #[serde(default = "default_spread")]
    pub spread: f64,
    /// Hygroscopicity κ of κ-Köhler theory (Petters and Kreidenweis 2007):
    /// sodium chloride about 1.28, ammonium sulphate 0.61, aged organic
    /// aerosol 0.1; 0 for insoluble particles (soot, dust), which need
    /// `contact_angle`.
    pub kappa: f64,
    /// Contact angle (degrees) of water on insoluble particles (κ = 0;
    /// 0 wets fully): the heterogeneous nucleation of Fletcher (1958).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact_angle: Option<f64>,
    /// Nuclei per kg of gas at the start (default `number`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<f64>,
    /// Nuclei per kg of the gas entering through a boundary, by boundary
    /// name (default `number`).
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub boundary: std::collections::BTreeMap<String, f64>,
}

fn default_spread() -> f64 {
    1.8
}

impl NucleiSection {
    /// The size distribution of the dry radii.
    pub fn distribution(&self) -> nk::LogNormal {
        nk::LogNormal {
            r_g: self.median_radius,
            sigma_g: self.spread,
        }
    }

    /// cos θ of the contact angle (1: wetting).
    pub fn cos_contact(&self) -> f64 {
        self.contact_angle.unwrap_or(0.0).to_radians().cos()
    }
}

fn default_vapour() -> String {
    "H2O".into()
}
fn default_nodes() -> usize {
    2
}
fn one() -> f64 {
    1.0
}
fn default_diffusivity() -> f64 {
    1e-9
}
fn default_sub_steps() -> usize {
    400
}

impl Default for FogSection {
    fn default() -> Self {
        Self {
            vapour: default_vapour(),
            liquid: None,
            liquid_properties: None,
            nodes: default_nodes(),
            nucleation: Nucleation::default(),
            factor: 1.0,
            liquid_density: None,
            diffusivity: default_diffusivity(),
            max_sub_steps: default_sub_steps(),
            handover_radius: None,
            nuclei: Vec::new(),
            turbulence: None,
            optics: None,
            growth: Growth::Auto,
            non_isothermal: None,
            coagulation: None,
            drift: None,
            initial: None,
            boundary: Default::default(),
        }
    }
}

/// `[fog.liquid_properties]`: the liquid of a vapour by its numbers (fog
/// track C11).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LiquidProperties {
    /// The Antoine equation of the vapour pressure as the NIST WebBook
    /// lists it: A, B, C of log₁₀(p/bar) = A − B/(T + C), T in K. It is
    /// continued below the freezing point for the supercooled droplets.
    pub antoine: [f64; 3],
    /// Surface tension (N/m) at `temperature`; at other temperatures
    /// σ ∝ (1 − T/T_c)^(11/9) (Guggenheim 1945).
    pub surface_tension: f64,
    /// Critical temperature (K).
    pub critical_temperature: f64,
    /// Specific heat of the liquid (J/(kg K)).
    pub specific_heat: f64,
    /// Latent heat (J/kg) at `temperature`. Default: that of the Antoine
    /// equation with an ideal vapour (Clausius–Clapeyron).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub latent_heat: Option<f64>,
    /// Temperature (K) of `surface_tension` and `latent_heat` (default
    /// 298.15).
    #[serde(default = "t_standard")]
    pub temperature: f64,
}

fn t_standard() -> f64 {
    298.15
}

impl LiquidProperties {
    /// The liquid of the kernels.
    fn liquid(&self) -> nk::AntoineLiquid {
        let ln10 = core::f64::consts::LN_10;
        let [a, b, c] = self.antoine;
        nk::AntoineLiquid {
            antoine: [a * ln10 + 1e5f64.ln(), b * ln10, c],
            sigma: self.surface_tension,
            t_sigma: self.temperature,
            t_critical: self.critical_temperature,
        }
    }

    /// The condensed species of the vapour record `v`: a constant c_p, the
    /// enthalpy of the vapour less the latent heat at `temperature` (no
    /// entropy constant: not for chemical equilibrium).
    fn record(&self, v: &crate::species::Record) -> crate::species::Record {
        let t = self.temperature;
        let gas = v.kernel();
        let latent = self
            .latent_heat
            .unwrap_or_else(|| self.liquid().latent_heat(t, v.molar_mass));
        let r = ks::R / v.molar_mass;
        let cp = self.specific_heat / r;
        let h = gas.h_over_rt(t) * t - latent / r - cp * t;
        let row = vec![cp, 0.0, 0.0, 0.0, 0.0, h, 0.0];
        crate::species::Record {
            composition: v.composition.clone(),
            molar_mass: v.molar_mass,
            temperature: vec![0.5 * t, t, self.critical_temperature],
            coefficients: vec![row.clone(), row],
            geometry: "condensed".into(),
            well_depth: 0.0,
            diameter: 0.0,
            dipole: 0.0,
            polarizability: 0.0,
            rotational_relaxation: 0.0,
        }
    }
}

/// The vapours whose liquid the library has (C11): species, name of the
/// liquid in [`foehncraft_kernels::liquids`].
pub const LIBRARY: [(&str, &str); 5] = [
    ("NC7H16", "n-heptane"),
    ("NC12H26", "n-dodecane"),
    ("IC8H18", "iso-octane"),
    ("CH3OH", "methanol"),
    ("NH3", "ammonia"),
];

/// Puts the condensed species that `[fog.liquid_properties]` describes into
/// the species data of the case (C11). Settings that cannot make one are
/// left to [`validate`].
pub fn attach_liquid(case: &mut crate::case::FlowCase) {
    let (Some(f), Some(s)) = (&case.fog, case.species.as_mut()) else {
        return;
    };
    let Some(p) = &f.liquid_properties else {
        return;
    };
    let v = s
        .records
        .get(&f.vapour)
        .or_else(|| crate::species::database().get(&f.vapour));
    if let Some(r) = v.map(|v| p.record(v)) {
        s.records.insert(f.liquid(), r);
    }
}

impl FogSection {
    /// The condensed species of the fog liquid (`liquid`, or the vapour
    /// with `(L)`).
    pub fn liquid(&self) -> String {
        self.liquid
            .clone()
            .unwrap_or_else(|| format!("{}(L)", self.vapour))
    }

    /// The library liquid of the vapour (C11), `None` for water and for a
    /// vapour that is not in [`LIBRARY`].
    fn library(&self) -> Option<&'static str> {
        LIBRARY
            .iter()
            .find(|(v, _)| *v == self.vapour)
            .map(|(_, l)| *l)
    }

    /// The vapour pressure and the surface tension of the fog liquid (C11);
    /// `None` for a vapour without data.
    pub fn liquid_law(&self) -> Option<nk::FogLiquid> {
        if let Some(p) = &self.liquid_properties {
            return Some(nk::FogLiquid::Given(p.liquid()));
        }
        if self.vapour == "H2O" {
            return Some(nk::FogLiquid::Water);
        }
        self.library()
            .and_then(foehncraft_kernels::liquids::index_of)
            .map(nk::FogLiquid::Library)
    }

    /// Density of the fog liquid (kg/m³): `liquid_density` or its default.
    pub fn rho_l(&self) -> f64 {
        self.liquid_density.unwrap_or_else(|| {
            match self
                .library()
                .and_then(foehncraft_kernels::liquids::by_name)
            {
                Some(l) => l.density(298.15f64.min(l.tb)),
                None => 998.0,
            }
        })
    }

    /// Number of transported moments, 2N.
    pub fn moments(&self) -> usize {
        2 * self.nodes
    }

    /// The β-PDF of the turbulence–nucleation interaction (C7), `None`
    /// with the cell mean.
    pub fn pdf(&self) -> Option<&FogTurbulence> {
        self.turbulence
            .as_ref()
            .filter(|t| t.model == FogTurbulenceModel::BetaPdf)
    }

    /// The variance of the mixture fraction is a transported field (C7).
    pub fn transports_variance(&self) -> bool {
        self.pdf()
            .is_some_and(|t| t.variance == FogVariance::Transported)
    }
}

/// Scale of the transported nuclei numbers (per kg): 10⁹ per kg is 1.
pub const NUCLEI_SCALE: f64 = 1e-9;

/// The field of all the nuclei of a population per kg (activated or not).
pub fn nuclei_field(name: &str) -> String {
    format!("fog_nuclei_{name}")
}

/// The field of the nuclei of a population not activated (free) per kg.
pub fn free_field(name: &str) -> String {
    format!("fog_free_{name}")
}

/// The field of the dry volume of the nuclei inside the droplets, Σ r_d³
/// per kg (scaled as μ₃).
pub const CORE_FIELD: &str = "fog_core";
/// The field of the hygroscopic part of the nuclei inside the droplets,
/// Σ κ r_d³ per kg (scaled as μ₃).
pub const SOLUTE_FIELD: &str = "fog_solute";

/// Smallest radius of a fog node (m): about a water molecule.
pub const NODE_RADIUS_MIN: f64 = 1e-10;
/// Largest radius of a fog node (m): fog droplets stay well below it
/// (larger drops are for the parcels, C3).
pub const NODE_RADIUS_MAX: f64 = 50e-6;

/// The realisable moment set nearest to `mu` (the first `nm`): no fog
/// without droplets (μ₀ ≤ 0) or, with μ₃ carried, without liquid; else the
/// moments of its quadrature when the set needed fewer nodes or a node
/// lies outside [`NODE_RADIUS_MIN`], [`NODE_RADIUS_MAX`] (the radius
/// clamped, the weight kept). A node far outside comes from a cell whose
/// moments were limited apart by the transport, such as μ₀ near zero with
/// μ₁ not; its μ₂ = μ₁²/μ₀ would be without bound. μ₃ is kept where it is
/// carried (the liquid) and the radii follow it ([`tie_moments`]), unless a
/// node was clamped.
pub fn realisable(
    mu: [f64; 2 * nk::MAX_NODES],
    nm: usize,
    nodes: usize,
) -> [f64; 2 * nk::MAX_NODES] {
    let zero = [0.0; 2 * nk::MAX_NODES];
    if !(mu[0] > 0.0) || (nm > 3 && !(mu[3] > 0.0)) {
        return zero;
    }
    let mut q = nk::quadrature(&mu[..nm], nodes);
    if q.n == 0 {
        return zero;
    }
    let mut clamped = false;
    for i in 0..q.n {
        let r = q.r[i].clamp(NODE_RADIUS_MIN, NODE_RADIUS_MAX);
        if r != q.r[i] {
            clamped = true;
            q.r[i] = r;
        }
    }
    if !q.reduced && !clamped {
        return mu;
    }
    let mut m = zero;
    nk::moments_of(&q, &mut m[..nm]);
    if nm > 3 && !clamped {
        // (fewer nodes: their radii follow the liquid)
        m = tie_moments(m, nm, nodes, mu[3]);
    }
    m
}

/// The moments `mu` (the first `nm`) with their volume set to `mu3`: every
/// radius is scaled by the same factor, so the number of droplets and the
/// shape of the size distribution stay. (Setting μ₃ alone, as before C8,
/// broke the set wherever the transport had limited μ₃ and the liquid
/// apart: μ₁²/μ₀ < μ₂ held no longer, the quadrature fell back to one node,
/// whose own μ₃ differed from the liquid again, and the size spread was
/// lost for good downstream of the first such cell.) One node (μ₃ not
/// carried) takes the radius of the liquid over its number.
pub fn tie_moments(
    mut mu: [f64; 2 * nk::MAX_NODES],
    nm: usize,
    nodes: usize,
    mu3: f64,
) -> [f64; 2 * nk::MAX_NODES] {
    if !(mu[0] > 0.0 && mu3 > 0.0) {
        if nm > 3 {
            mu[3] = mu3;
        }
        return mu;
    }
    if nm <= 3 {
        mu[1] = mu[0] * cbrt(mu3 / mu[0]);
        return mu;
    }
    let q = nk::quadrature(&mu[..nm], nodes);
    if q.n == 0 {
        // (no radii at all: droplets of one size)
        let r = cbrt(mu3 / mu[0]);
        for k in 1..nm {
            mu[k] = mu[k - 1] * r;
        }
        return mu;
    }
    if q.reduced {
        let m0 = mu[0];
        nk::moments_of(&q, &mut mu[..nm]);
        mu[0] = m0;
    }
    let s = cbrt(mu3 / mu[3]);
    let mut f = 1.0;
    for m in mu.iter_mut().take(nm).skip(1) {
        f *= s;
        *m *= f;
    }
    mu[3] = mu3;
    mu
}

/// True when `name` is a transported field of the fog of `case` (its
/// moments, nuclei, core and solute; C5: they are integrated to first
/// order in time).
pub fn is_fog_field(case: &crate::case::FlowCase, name: &str) -> bool {
    let Some(f) = &case.fog else {
        return false;
    };
    (0..f.moments()).any(|k| moment_field(k) == name)
        || name == CORE_FIELD && !f.nuclei.is_empty()
        || name == SOLUTE_FIELD && !f.nuclei.is_empty()
        || name == VARIANCE_FIELD && f.transports_variance()
        || f.nuclei
            .iter()
            .any(|n| nuclei_field(&n.name) == name || free_field(&n.name) == name)
}

/// The scalar field of moment `k`.
pub fn moment_field(k: usize) -> String {
    format!("fog_m{k}")
}

pub(crate) fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FOG, msg).key(key))
}

/// The checks of `[fog]` (FOG001).
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let Some(f) = &case.fog else {
        return Ok(());
    };
    if case.energy.is_none() {
        return Err(bad("fog", "[fog] needs the energy equation ([energy])"));
    }
    if case.time.is_none() {
        return Err(bad("fog", "[fog] needs a transient case ([time])"));
    }
    if case.solver.outer_iterations < 2 {
        return Err(bad(
            "solver.outer_iterations",
            "[fog] needs [solver] outer_iterations ≥ 2: the mixture's h-form correction of the \
             energy equation is deferred in the temperature, with one outer iteration per step \
             the first law of a fog box stays about 10⁻³ open (2 close it to 10⁻¹⁰)",
        ));
    }
    let Some(s) = &case.species else {
        return Err(bad(
            "fog",
            "[fog] needs [species] with its vapour and liquid",
        ));
    };
    if s.properties != crate::species::PropertyModel::Mixture {
        return Err(bad(
            "species.properties",
            "[fog] needs [species] properties = \"mixture\" (the fog liquid is a species of the mixture)",
        ));
    }
    validate_liquid(case, f)?;
    let liquid = f.liquid();
    let r = crate::species::Resolved::of(s)?;
    let pos = |n: &str| r.names.iter().position(|x| x == n);
    if pos(&f.vapour).is_none() {
        return Err(bad(
            "fog.vapour",
            format!("[fog] vapour `{}` is not in [species] names", f.vapour),
        ));
    }
    match pos(&liquid) {
        None => {
            return Err(bad(
                "fog.liquid",
                format!("[fog] liquid `{liquid}` is not in [species] names"),
            ));
        }
        Some(i) if i + 1 == r.names.len() => {
            return Err(bad(
                "fog.liquid",
                "[fog] the liquid cannot be the closure species",
            ));
        }
        Some(i) if !r.data[i].is_condensed() => {
            return Err(bad(
                "fog.liquid",
                format!("[fog] liquid `{liquid}` is not a condensed species"),
            ));
        }
        _ => {}
    }
    if !(1..=nk::MAX_NODES).contains(&f.nodes) {
        return Err(bad(
            "fog.nodes",
            format!("[fog] nodes must be 1 to {}", nk::MAX_NODES),
        ));
    }
    if !(f.factor > 0.0 && f.factor.is_finite()) {
        return Err(bad("fog.factor", "[fog] factor must be > 0"));
    }
    if !(f.rho_l() > 0.0) || !(f.diffusivity >= 0.0) || f.max_sub_steps == 0 {
        return Err(bad(
            "fog",
            "[fog] liquid_density must be > 0, diffusivity ≥ 0 and max_sub_steps ≥ 1",
        ));
    }
    if let Some(r) = f.handover_radius {
        validate_handover(case, r)?;
    }
    validate_nuclei(case, f)?;
    if f.pdf().is_some() {
        streams(case)?;
    }
    if let Some(ch) = &case.chemistry {
        use crate::chemistry::edc::Interaction;
        if matches!(ch.interaction, Interaction::Table | Interaction::FlameSpeed) {
            return Err(bad(
                "chemistry.interaction",
                format!(
                    "[fog] works with the interactions laminar, edm, edc and pasr of \
                     [chemistry], not with \"{}\": it holds the gas at burnt states without a \
                     liquid",
                    ch.interaction.name()
                ),
            ));
        }
        if f.pdf().is_some() {
            return Err(bad(
                "fog.turbulence.model",
                "[fog.turbulence] model = \"beta-pdf\" takes the states of the pockets from the \
                 mixing line of two streams, which reactions leave: use the cell mean (no \
                 [fog.turbulence]) with [chemistry]",
            ));
        }
    }
    crate::fog_drift::validate(case)?;
    validate_sizes(case, f, &r)?;
    if let Some(o) = &f.optics {
        if o.model == OpticsModel::Geometric && !o.table.is_empty() {
            return Err(bad(
                "fog.optics.table",
                "[fog.optics] a table goes with model = \"mie\", not \"geometric\"",
            ));
        }
        FogOpticsSetup::of(f)?;
    }
    Ok(())
}

/// The checks of the vapour and its liquid (FOG001, C11).
pub(crate) fn validate_liquid(case: &crate::case::FlowCase, f: &FogSection) -> Result<()> {
    const KEY: &str = "fog.liquid_properties";
    let Some(p) = &f.liquid_properties else {
        if f.liquid_law().is_none() {
            let known: Vec<&str> = LIBRARY.iter().map(|l| l.0).collect();
            return Err(bad(
                "fog.vapour",
                format!(
                    "[fog] vapour `{}`: the library has the liquids of H2O, {}; give those of \
                     another species in [fog.liquid_properties] (antoine, surface_tension, \
                     critical_temperature, specific_heat) with [fog] liquid_density",
                    f.vapour,
                    known.join(", ")
                ),
            ));
        }
        return Ok(());
    };
    let key = |k: &str| format!("{KEY}.{k}");
    if f.liquid_density.is_none() {
        return Err(bad(
            "fog.liquid_density",
            "[fog.liquid_properties] needs the density of that liquid in [fog] liquid_density \
             (kg/m³)",
        ));
    }
    let [a, b, c] = p.antoine;
    let t = p.temperature;
    if !(p.critical_temperature > 0.0 && p.critical_temperature.is_finite())
        || !(t > 0.0 && t < p.critical_temperature)
    {
        return Err(bad(
            &key("critical_temperature"),
            "[fog.liquid_properties] critical_temperature (K) must be above temperature, and \
             that above 0",
        ));
    }
    let psat = p.liquid().saturation_pressure(t);
    if !(a.is_finite() && b > 0.0 && t + c > 0.0) || !(1e-6..1e8).contains(&psat) {
        return Err(bad(
            &key("antoine"),
            format!(
                "[fog.liquid_properties] antoine gives a vapour pressure of {psat:.3e} Pa at \
                 {t} K: A, B, C must be those of log10(p/bar) = A − B/(T + C), T in K (the form \
                 of the NIST WebBook)"
            ),
        ));
    }
    for (k, v) in [
        ("surface_tension", Some(p.surface_tension)),
        ("specific_heat", Some(p.specific_heat)),
        ("latent_heat", p.latent_heat),
    ] {
        if v.is_some_and(|v| !(v > 0.0 && v.is_finite())) {
            return Err(bad(
                &key(k),
                format!("[fog.liquid_properties] {k} must be > 0"),
            ));
        }
    }
    let known = case
        .species
        .as_ref()
        .is_some_and(|s| s.records.contains_key(&f.vapour))
        || crate::species::database().contains_key(&f.vapour);
    if !known {
        return Err(bad(
            "fog.vapour",
            format!(
                "[fog] vapour `{}` is not in the species data or in the mechanism of [chemistry]",
                f.vapour
            ),
        ));
    }
    Ok(())
}

/// The checks of `[fog.initial]` and `[fog.boundary.<name>]` (FOG001).
fn validate_sizes(
    case: &crate::case::FlowCase,
    f: &FogSection,
    r: &crate::species::Resolved,
) -> Result<()> {
    let il = r
        .names
        .iter()
        .position(|n| *n == f.liquid())
        .context("fog liquid")?;
    let one = |s: &DropletSizes, key: &str, c: Option<&crate::species::Composition>| {
        if !(s.median_radius >= 1e-9 && s.median_radius <= NODE_RADIUS_MAX) {
            return Err(bad(
                &format!("{key}.median_radius"),
                format!("[{key}] median_radius must be 1 nm to 50 µm (in metres, e.g. 5e-6)"),
            ));
        }
        if !(s.spread >= 1.0 && s.spread <= 3.0) {
            return Err(bad(
                &format!("{key}.spread"),
                format!("[{key}] spread must be 1 to 3"),
            ));
        }
        let y = match c {
            Some(c) => r.mass_fractions(c, key)?[il].number(),
            None => None,
        };
        if !y.is_some_and(|y| y > 0.0) {
            return Err(bad(
                key,
                format!(
                    "[{key}] gives the sizes of droplets, their number follows from the fog \
                     liquid: give the gas there a constant mass fraction of {} above 0",
                    f.liquid()
                ),
            ));
        }
        Ok(())
    };
    if let Some(s) = &f.initial {
        one(s, "fog.initial", case.species.as_ref().map(|s| &s.initial))?;
    }
    for (b, s) in &f.boundary {
        one(
            s,
            &format!("fog.boundary.{b}"),
            case.boundary_species.get(b),
        )?;
    }
    Ok(())
}

/// The two streams of the fog's mixture fraction (C7): temperature (K) and
/// mass fractions of all species (the closure last), stream 0 first.
#[derive(Debug, Clone, PartialEq)]
pub struct Streams {
    /// Temperatures of stream 0 and stream 1.
    pub t: [f64; 2],
    /// Mass fractions of stream 0 and stream 1.
    pub y: [Vec<f64>; 2],
}

/// The two streams of `[fog.turbulence]` (FOG001): stream 1 the gas of the
/// `stream` boundaries (all the same), stream 0 that of `ambient` or the
/// start gas. Each is a constant temperature and constant mass fractions.
pub fn streams(case: &crate::case::FlowCase) -> Result<Streams> {
    const KEY: &str = "fog.turbulence";
    let Some(f) = &case.fog else {
        return Err(bad("fog", "[fog] is missing"));
    };
    let Some(tu) = f.pdf() else {
        return Err(bad(KEY, "[fog.turbulence] model is not beta-pdf"));
    };
    let s = case.species.as_ref().context("[species]")?;
    let r = crate::species::Resolved::of(s)?;
    if case.turbulence.is_laminar() || case.les.is_some() {
        return Err(bad(
            "fog.turbulence.model",
            "[fog.turbulence] model = \"beta-pdf\" needs a RANS turbulence model ([turbulence] model): \
             the variance of the mixture fraction comes from its k, ε and ν_t",
        ));
    }
    if !(8..=foehncraft_kernels::beta_pdf::MAX_POINTS).contains(&tu.points) {
        return Err(bad(
            "fog.turbulence.points",
            format!(
                "[fog.turbulence] points must be 8 to {}",
                foehncraft_kernels::beta_pdf::MAX_POINTS
            ),
        ));
    }
    if !(tu.diffusivity >= 0.0 && tu.diffusivity.is_finite()) {
        return Err(bad(
            "fog.turbulence.diffusivity",
            "[fog.turbulence] diffusivity must be ≥ 0 (m²/s)",
        ));
    }
    if !(0.0..=1.0).contains(&tu.initial) {
        return Err(bad(
            "fog.turbulence.initial",
            "[fog.turbulence] initial (the mixture fraction at the start) must be 0 to 1",
        ));
    }
    if tu.stream.is_empty() {
        return Err(bad(
            "fog.turbulence.stream",
            "[fog.turbulence] stream: name the boundaries of stream 1 (mixture fraction 1), \
             e.g. stream = [\"nozzle\"]",
        ));
    }
    let number = |v: &crate::expr::Scalar| v.number();
    let closed = |y: &[crate::expr::Scalar], key: &str, what: &str| -> Result<Vec<f64>> {
        let mut v = Vec::with_capacity(y.len() + 1);
        for s in y {
            match s.number() {
                Some(x) => v.push(x),
                None => {
                    return Err(bad(
                        key,
                        format!("[fog.turbulence] the mass fractions of {what} must be numbers"),
                    ));
                }
            }
        }
        let rest: f64 = v.iter().sum();
        v.push((1.0 - rest).max(0.0));
        Ok(v)
    };
    // the state of the gas that enters through boundary `b`
    let of_boundary = |b: &str, key: &str| -> Result<(f64, Vec<f64>)> {
        if !case.boundary.contains_key(b) {
            return Err(bad(
                key,
                format!("[fog.turbulence] boundary `{b}`: there is no such boundary"),
            ));
        }
        let t = case
            .boundary_energy
            .get(b)
            .and_then(|e| e.temperature.as_ref())
            .and_then(number);
        let y = case.boundary_species.get(b);
        let (Some(t), Some(y)) = (t, y) else {
            return Err(bad(
                key,
                format!(
                    "[fog.turbulence] boundary `{b}` needs a constant temperature \
                     ([boundary.{b}.energy] temperature) and constant mass fractions \
                     ([boundary.{b}.species]): its gas is a stream of the mixture fraction"
                ),
            ));
        };
        let y = r.mass_fractions(y, &format!("boundary.{b}.species"))?;
        Ok((t, closed(&y, key, b)?))
    };
    let one = {
        let mut first: Option<(f64, Vec<f64>)> = None;
        for b in &tu.stream {
            let st = of_boundary(b, "fog.turbulence.stream")?;
            if let Some(f0) = &first {
                let same = (f0.0 - st.0).abs() < 1e-6
                    && f0.1.iter().zip(&st.1).all(|(a, b)| (a - b).abs() < 1e-9);
                if !same {
                    return Err(bad(
                        "fog.turbulence.stream",
                        "[fog.turbulence] stream: the boundaries of stream 1 must carry the same gas",
                    ));
                }
            }
            first.get_or_insert(st);
        }
        first.context("stream 1")?
    };
    let zero = match &tu.ambient {
        Some(b) => {
            if tu.stream.contains(b) {
                return Err(bad(
                    "fog.turbulence.ambient",
                    format!("[fog.turbulence] ambient `{b}` is also a boundary of stream 1"),
                ));
            }
            of_boundary(b, "fog.turbulence.ambient")?
        }
        None => {
            let e = case.energy.as_ref().context("[energy]")?;
            let Some(t) = e.initial.number() else {
                return Err(bad(
                    "fog.turbulence.ambient",
                    "[fog.turbulence] without `ambient` the start gas is stream 0: it needs a \
                     constant [energy] initial (or name the boundary of stream 0 in `ambient`)",
                ));
            };
            let y = r.mass_fractions(&s.initial, "species.initial")?;
            (t, closed(&y, "fog.turbulence.ambient", "the start gas")?)
        }
    };
    let iv = r.names.iter().position(|n| *n == f.vapour);
    let il = r.names.iter().position(|n| *n == f.liquid());
    let water = |y: &[f64]| iv.map_or(0.0, |i| y[i]) + il.map_or(0.0, |i| y[i]);
    if (one.0 - zero.0).abs() < 1e-3 && (water(&one.1) - water(&zero.1)).abs() < 1e-7 {
        return Err(bad(
            "fog.turbulence.stream",
            "[fog.turbulence] the two streams have the same temperature and water: their mixing \
             makes no fluctuations of the saturation",
        ));
    }
    Ok(Streams {
        t: [zero.0, one.0],
        y: [zero.1, one.1],
    })
}

/// The checks of `[[fog.nuclei]]` (FOG001).
fn validate_nuclei(case: &crate::case::FlowCase, f: &FogSection) -> Result<()> {
    if f.nuclei.len() > MAX_NUCLEI {
        return Err(bad(
            "fog.nuclei",
            format!("[fog] at most {MAX_NUCLEI} nuclei populations"),
        ));
    }
    let mut names = std::collections::BTreeSet::new();
    for (i, n) in f.nuclei.iter().enumerate() {
        let key = |k: &str| format!("fog.nuclei[{i}].{k}");
        if n.name.is_empty()
            || !n
                .name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '_')
        {
            return Err(bad(
                &key("name"),
                format!(
                    "[[fog.nuclei]] name `{}`: letters, digits and _ only",
                    n.name
                ),
            ));
        }
        if !names.insert(n.name.clone()) {
            return Err(bad(
                &key("name"),
                format!("[[fog.nuclei]] name `{}` twice", n.name),
            ));
        }
        let count = |k: &str, v: f64| {
            if v >= 0.0 && v.is_finite() {
                Ok(())
            } else {
                Err(bad(
                    &key(k),
                    format!("[[fog.nuclei]] {k} must be ≥ 0 (per kg)"),
                ))
            }
        };
        count("number", n.number)?;
        if let Some(v) = n.initial {
            count("initial", v)?;
        }
        for (b, v) in &n.boundary {
            count(&format!("boundary.{b}"), *v)?;
            if !case.boundary.contains_key(b) {
                return Err(bad(
                    &key(&format!("boundary.{b}")),
                    format!("[[fog.nuclei]] boundary `{b}`: there is no such boundary"),
                ));
            }
        }
        if !(n.median_radius >= 1e-9 && n.median_radius <= 10e-6) {
            return Err(bad(
                &key("median_radius"),
                "[[fog.nuclei]] median_radius must be 1 nm to 10 µm (in metres, e.g. 5e-8)",
            ));
        }
        if !(n.spread >= 1.0 && n.spread <= 4.0) {
            return Err(bad(&key("spread"), "[[fog.nuclei]] spread must be 1 to 4"));
        }
        if !(n.kappa >= 0.0 && n.kappa <= 2.0) {
            return Err(bad(&key("kappa"), "[[fog.nuclei]] kappa must be 0 to 2"));
        }
        if n.kappa > 0.0 && f.vapour != "H2O" {
            return Err(bad(
                &key("kappa"),
                format!(
                    "[[fog.nuclei]] kappa (the hygroscopicity) is defined for water: the nuclei \
                     of a fog of {} are insoluble (kappa = 0 with contact_angle)",
                    f.vapour
                ),
            ));
        }
        match n.contact_angle {
            Some(_) if n.kappa > 0.0 => {
                return Err(bad(
                    &key("contact_angle"),
                    "[[fog.nuclei]] contact_angle is for insoluble nuclei (kappa = 0)",
                ));
            }
            Some(a) if !(0.0..=180.0).contains(&a) => {
                return Err(bad(
                    &key("contact_angle"),
                    "[[fog.nuclei]] contact_angle must be 0 to 180 degrees",
                ));
            }
            None if n.kappa == 0.0 => {
                return Err(bad(
                    &key("contact_angle"),
                    "[[fog.nuclei]] kappa = 0 (insoluble) needs contact_angle (degrees)",
                ));
            }
            _ => {}
        }
    }
    Ok(())
}

/// The checks of `[fog] handover_radius` (FOG001): the parcels that take
/// the fog over are those of a two-way spray of water that evaporates into
/// the fog's vapour, so that the books of mass and energy close.
fn validate_handover(case: &crate::case::FlowCase, r: f64) -> Result<()> {
    const KEY: &str = "fog.handover_radius";
    if !(r > 0.0 && r.is_finite()) {
        return Err(bad(KEY, "[fog] handover_radius must be > 0 (m)"));
    }
    if r > 1e-3 {
        return Err(bad(
            KEY,
            format!(
                "[fog] handover_radius = {r} m: fog droplets are far below a millimetre; \
                 give the radius in metres (e.g. 5e-6)"
            ),
        ));
    }
    let s = &case.spray;
    let need = |what: &str| {
        bad(
            KEY,
            format!("[fog] handover_radius hands the fog over to spray parcels: it needs {what}"),
        )
    };
    if s.liquid.vapour.as_deref() != Some(case.fog.as_ref().map_or("H2O", |f| f.vapour.as_str())) {
        return Err(need(&format!(
            "[spray.liquid] vapour = \"{}\" (the fog's vapour)",
            case.fog.as_ref().map_or("H2O", |f| f.vapour.as_str())
        )));
    }
    if !s.evaporation.on() {
        return Err(need(
            "[spray.evaporation] on (the handed-over droplets evaporate and grow as parcels)",
        ));
    }
    if !s.coupling.two_way() {
        return Err(need("[spray.coupling] mode = \"two-way\""));
    }
    if s.steady.is_some() {
        return Err(need("a transient spray (no [spray.steady])"));
    }
    if case.energy.as_ref().is_some_and(|e| !e.mixture_enthalpy) {
        return Err(need(
            "[energy] mixture_enthalpy on (the liquid leaves the gas at its own enthalpy h_s,l)",
        ));
    }
    Ok(())
}

/// True when the fog of `case` hands droplets over to parcels (C3, D400).
pub fn hands_over(case: &crate::case::FlowCase) -> bool {
    case.fog
        .as_ref()
        .is_some_and(|f| f.handover_radius.is_some())
}

/// One row of `fog.csv`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct Row {
    /// Time at the end of the step (s).
    pub time: f64,
    /// Vapour condensed into fog in the step per second (kg/s; negative:
    /// fog evaporated).
    pub condensed_kg_s: f64,
    /// Latent heat the fog gave the gas per second (W).
    pub latent_w: f64,
    /// Droplets nucleated per second (1/s).
    pub nucleated_s: f64,
    /// Fog liquid in the domain at the start of the step (kg).
    pub liquid_kg: f64,
    /// Fog droplets in the domain at the start of the step.
    pub number: f64,
    /// Largest saturation ratio of a cell at the start of the step.
    pub max_saturation: f64,
    /// Cells whose fog step used all its sub-steps.
    pub capped_cells: usize,
    /// Sub-steps of all cells in the step.
    pub sub_steps: u64,
    /// Liquid handed over to parcels in the step per second (kg/s; C3).
    pub handover_kg_s: f64,
    /// Parcels made by the handover in the step.
    pub handover_parcels: usize,
    /// Water in the gas at the start of the step, vapour plus fog liquid
    /// (kg).
    pub water_kg: f64,
    /// Nuclei activated per second (1/s; C6).
    pub activated_s: f64,
    /// Droplets that fell back to nuclei or evaporated away per second
    /// (1/s; C5, C6).
    pub removed_s: f64,
    /// Cells whose fog step integrated over the β-PDF of the mixture
    /// fraction (C7).
    pub pdf_cells: usize,
    /// Largest saturation ratio of a cell averaged over its β-PDF at the
    /// start of the step (C7).
    pub max_pdf_saturation: f64,
    /// Droplets the nucleation rate averaged over the β-PDF gives per
    /// second at the start state of the step, in the cells that keep them
    /// (1/s; C7).
    pub pdf_nucleation_s: f64,
    /// Droplets the rate at the cell-mean state gives per second at the
    /// start state of the step, for comparison (1/s; C7).
    pub mean_nucleation_s: f64,
    /// Droplets lost by merging per second (1/s; C8).
    pub merged_s: f64,
    /// Liquid deposited on the walls per second (kg/s; C8).
    pub deposited_kg_s: f64,
    /// Droplets deposited on the walls per second (1/s; C8).
    pub deposited_s: f64,
    /// Cells whose droplets would have left faster than the time step
    /// resolves: their drift was cut (C8).
    pub limited_cells: usize,
}

/// The fog of a case.
pub struct Fog {
    cfg: FogSection,
    /// The vapour pressure and surface tension of the liquid (C11).
    liquid: nk::FogLiquid,
    /// Density of the liquid (kg/m³).
    rho_l: f64,
    /// The gas reacts (`[chemistry]`, C11).
    reacting: bool,
    /// The species data, the closure last.
    species: Vec<ks::Species>,
    /// Field names of the transported species (the closure has none).
    fields: Vec<String>,
    iv: usize,
    il: usize,
    volume: Vec<f64>,
    p0: f64,
    /// Rows of the steps.
    pub rows: Vec<Row>,
    capped: usize,
    /// The field of the liquid species (`Y_H2O(L)`).
    liquid_field: String,
    /// Density of the parcels' liquid (`[spray.liquid] density`), with a
    /// handover (C3, D400).
    rho_p: f64,
    /// The droplets of the step to hand over to parcels once the step is
    /// taken.
    pending: Vec<foehncraft_particles::FogDrops>,
    /// The scalars take BDF2 from their second step (C5: the implicit
    /// sinks are sized with the leading coefficient a₀ of the step).
    second_order: bool,
    /// (end time, Δt) of the steps taken: the last and the one before.
    steps: [(f64, f64); 2],
    /// The β-PDF of the turbulence–nucleation interaction (C7).
    pdf: Option<PdfSetup>,
    /// The growth law, resolved (never `Auto`; C10).
    growth: Growth,
    /// The rate takes Kantrowitz's correction (C10).
    non_isothermal: bool,
    /// The gravity of the merging droplets (m/s²; C8).
    g: f64,
    /// Settling and deposition (C8; [`Fog::attach_drift`]).
    drift: Option<crate::fog_drift::Drift>,
    /// Cells whose drift was cut, over the run (C8).
    limited: usize,
}

/// The β-PDF of a fog's mixture fraction (C7, D488): what does not change
/// over the run.
#[derive(Debug, Clone)]
struct PdfSetup {
    /// Bins of the quadrature.
    points: usize,
    /// The variance is a transported field (else algebraic).
    transported: bool,
    /// The turbulent Schmidt number of ξ and its variance (`[species]`).
    sc_t: f64,
    /// dY_i/dξ of every species (the closure last): the difference of the
    /// streams; the vapour takes that of the whole water (vapour and fog
    /// liquid), the liquid none (the fog liquid of a cell is the same at
    /// every ξ of its PDF).
    dy: Vec<f64>,
    /// dh/dξ (J/kg): the difference of the mixture enthalpies of the
    /// streams (formation included).
    dh: f64,
    /// The difference of the streams' temperatures (K): the first guess of
    /// the temperature at a ξ.
    dt: f64,
}

/// The points of the β-PDF of one cell at the start of its fog step (C7):
/// probability, temperature, vapour mass fraction (before the clamp at 0)
/// and moles per kg of the gas other than the vapour; the start mean of
/// the cell, whose changes in the step shift every point alike.
#[derive(Clone, Copy)]
struct PdfCell {
    n: usize,
    w: [f64; bp::MAX_POINTS],
    t: [f64; bp::MAX_POINTS],
    yv: [f64; bp::MAX_POINTS],
    rest: [f64; bp::MAX_POINTS],
    t0: f64,
    yv0: f64,
}

/// One point of the β-PDF during a sub-step (C7): probability, the state
/// of the fog kernel there and its saturation ratio.
#[derive(Clone, Copy)]
struct Pt {
    w: f64,
    inp: nk::FogInput,
    s: f64,
}

/// The nuclei of a cell (per m³; C6).
#[derive(Clone, Copy, Default)]
pub(crate) struct Nuclei {
    /// All nuclei of each population.
    pub(crate) total: [f64; MAX_NUCLEI],
    /// The free (not activated) nuclei of each population.
    pub(crate) free: [f64; MAX_NUCLEI],
    /// Σ r_d³ of the nuclei in droplets.
    pub(crate) core: f64,
    /// Σ κ r_d³ of the nuclei in droplets.
    pub(crate) solute: f64,
}

impl Nuclei {
    /// Activated nuclei of population p.
    pub(crate) fn active(&self, p: usize) -> f64 {
        (self.total[p] - self.free[p]).max(0.0)
    }

    /// Takes `w` droplets of the `mu0` out of the activated nuclei: their
    /// share of the core and solute leaves, and the nuclei become free
    /// again (`release`) or leave with the droplets (a handover).
    fn take(&mut self, w: f64, mu0: f64, np: usize, release: bool) {
        if !(w > 0.0) || !(mu0 > 0.0) {
            return;
        }
        let f = (w / mu0).min(1.0);
        self.core *= 1.0 - f;
        self.solute *= 1.0 - f;
        let act: f64 = (0..np).map(|p| self.active(p)).sum();
        if act <= 0.0 {
            return;
        }
        // the droplets of the nuclei: at most all activated ones
        let back = w.min(act);
        for p in 0..np {
            let d = back * self.active(p) / act;
            if release {
                self.free[p] = (self.free[p] + d).min(self.total[p]);
            } else {
                self.total[p] = (self.total[p] - d).max(self.free[p]);
            }
        }
    }

    /// The activated nuclei never outnumber the droplets `mu0`: those
    /// beyond are free again, and without droplets no core is left.
    fn tie(&mut self, mu0: f64, np: usize) {
        let act: f64 = (0..np).map(|p| self.active(p)).sum();
        if act > mu0.max(0.0) && act > 0.0 {
            let f = mu0.max(0.0) / act;
            for p in 0..np {
                self.free[p] = self.total[p] - self.active(p) * f;
            }
        }
        if !(mu0 > 0.0) {
            self.core = 0.0;
            self.solute = 0.0;
        }
        self.core = self.core.max(0.0);
        self.solute = self.solute.max(0.0);
    }
}

/// The state of a cell during its fog step.
#[derive(Clone, Copy)]
struct CellState {
    t: f64,
    yv: f64,
    yl: f64,
    mu: [f64; 2 * nk::MAX_NODES],
}

/// The outcome of the fog step of one cell.
#[derive(Clone, Copy, Default)]
struct CellStep {
    /// The nuclei at the end of the step.
    nuclei: Nuclei,
    activated: f64,
    removed: f64,
    dyv: f64,
    dmu: [f64; 2 * nk::MAX_NODES],
    nucleated: f64,
    s0: f64,
    steps: u32,
    capped: bool,
    /// Nodes handed over to parcels: (weight, radius, liquid mass) per m³.
    hand: [(f64, f64, f64); nk::MAX_NODES],
    nhand: usize,
    /// Temperature at the end of the fog step.
    t_end: f64,
    /// The step integrated over the β-PDF (C7).
    pdf: bool,
    /// At the start of the step (C7): the saturation ratio over the PDF,
    /// the nucleation rate over the PDF and at the cell mean (1/(m³ s)).
    s_pdf: f64,
    j_pdf: f64,
    j_mean: f64,
}

/// A cell after the drift and the merging of its droplets (C8), per m³.
#[derive(Clone, Copy, Default)]
struct MovedCell {
    mu: [f64; 2 * nk::MAX_NODES],
    nu: Nuclei,
    /// The change of the moments that made them realisable and tied them
    /// to the liquid, and that of the merging.
    tied: [f64; 2 * nk::MAX_NODES],
    merged: [f64; 2 * nk::MAX_NODES],
    /// Droplets lost by merging in the step.
    lost: f64,
    steps: u32,
    capped: bool,
}

/// The drift and the merging of a step (C8).
struct Moved {
    flux: Option<crate::fog_drift::Fluxes>,
    cells: Vec<MovedCell>,
}

impl Moved {
    /// The mass fractions `y` (the closure last) of cell `c` after the
    /// drift and the deposition; `h` is Δt/(ρV), `il` the liquid.
    fn fractions(&self, c: usize, h: f64, il: usize, y: &mut [f64]) {
        let Some(f) = &self.flux else {
            return;
        };
        let last = y.len() - 1;
        let mut sum = 0.0;
        for i in 0..last {
            let wall = if i == il { f.deposit[c] } else { 0.0 };
            y[i] = (y[i] + h * (f.species[i][c] - wall)).max(0.0);
            sum += y[i];
        }
        y[last] = (1.0 - sum).max(0.0);
    }

    /// The flux of moment `k` into cell `c` (m^k/s).
    fn moment_flux(&self, k: usize, c: usize) -> f64 {
        self.flux.as_ref().map_or(0.0, |f| f.moments[k][c])
    }

    /// The flux of the nuclei field `j` (in the order of the fields: all
    /// and free of each of the `np` populations, core, solute; scaled).
    fn nuclei_flux(&self, j: usize, np: usize, c: usize) -> f64 {
        let Some(f) = &self.flux else {
            return 0.0;
        };
        let v = NUMBER_SCALE * RADIUS_SCALE.powi(3);
        match j {
            _ if j < 2 * np && j.is_multiple_of(2) => f.active[j / 2][c] * NUCLEI_SCALE,
            _ if j < 2 * np => 0.0,
            _ if j == 2 * np => f.core[c] * v,
            _ => f.solute[c] * v,
        }
    }
}

impl Fog {
    /// The fog of `case` on cells of volume `volume`, `None` without
    /// `[fog]`.
    pub fn of(case: &crate::case::FlowCase, volume: &[f64]) -> Result<Option<Self>> {
        let Some(cfg) = case.fog.clone() else {
            return Ok(None);
        };
        let s = case.species.as_ref().context("[species]")?;
        let r = crate::species::Resolved::of(s)?;
        let iv = r
            .names
            .iter()
            .position(|n| *n == cfg.vapour)
            .context("fog vapour")?;
        let il = r
            .names
            .iter()
            .position(|n| *n == cfg.liquid())
            .context("fog liquid")?;
        // C10: a pure vapour has no species but the vapour and the liquid
        let pure = r
            .names
            .iter()
            .all(|n| *n == cfg.vapour || *n == cfg.liquid());
        let growth = match cfg.growth {
            Growth::Auto if pure || crate::compressible::wanted(case) => Growth::DropletTemperature,
            Growth::Auto => Growth::Mason,
            g => g,
        };
        let non_isothermal = cfg.non_isothermal.unwrap_or(pure);
        let fields = r
            .transported()
            .iter()
            .map(|n| crate::species::field_name(n))
            .collect();
        let pdf = match cfg.pdf() {
            None => None,
            Some(tu) => {
                let st = streams(case)?;
                let h = |y: &[f64], t: f64| -> f64 {
                    r.data
                        .iter()
                        .zip(y)
                        .map(|(sp, yi)| yi * sp.h_over_rt(t) * ks::R * t / sp.molar_mass)
                        .sum()
                };
                let mut dy: Vec<f64> = st.y[1].iter().zip(&st.y[0]).map(|(a, b)| a - b).collect();
                dy[iv] += dy[il];
                dy[il] = 0.0;
                Some(PdfSetup {
                    points: tu.points,
                    transported: tu.variance == FogVariance::Transported,
                    sc_t: s.turbulent_schmidt,
                    dh: h(&st.y[1], st.t[1]) - h(&st.y[0], st.t[0]),
                    dt: st.t[1] - st.t[0],
                    dy,
                })
            }
        };
        Ok(Some(Self {
            liquid: cfg.liquid_law().context("the fog's liquid")?,
            rho_l: cfg.rho_l(),
            reacting: case.chemistry.is_some(),
            cfg,
            species: r.data.clone(),
            fields,
            iv,
            il,
            volume: volume.to_vec(),
            p0: case.fluid.operating_pressure.unwrap_or(101_325.0),
            rows: Vec::new(),
            capped: 0,
            liquid_field: crate::species::field_name(&r.names[il]),
            rho_p: case.spray.liquid.density,
            pending: Vec::new(),
            second_order: case
                .time
                .as_ref()
                .is_some_and(|t| t.scheme != crate::transient::TimeScheme::Bdf1),
            steps: [(f64::NAN, 0.0); 2],
            pdf,
            growth,
            non_isothermal,
            g: match (
                &case.gravity,
                case.fog.as_ref().and_then(|f| f.coagulation.as_ref()),
            ) {
                (Some(g), Some(c)) if c.gravitational => {
                    let g = g.vector;
                    (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()
                }
                _ => 0.0,
            },
            drift: None,
            limited: 0,
        }))
    }

    /// The settling and deposition of `[fog.drift]` on the boundaries of
    /// `mesh` (C8; nothing without the table).
    pub fn attach_drift(
        &mut self,
        case: &crate::case::FlowCase,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
    ) {
        self.drift = self
            .cfg
            .drift
            .as_ref()
            .map(|d| crate::fog_drift::Drift::of(case, d, mesh, geo));
    }

    /// What each wall has taken since the start of the run, `None` without
    /// deposition (C8).
    pub fn deposits(&self) -> Option<Vec<crate::fog_drift::Deposit>> {
        self.drift
            .as_ref()
            .filter(|d| d.deposits())
            .map(|d| d.deposits_per_wall())
    }

    /// FOG003 when the drift of cells was cut (C8).
    pub fn drift_finding(&self) -> Option<Diagnostic> {
        (self.limited > 0).then(|| {
            Diagnostic::new(
                diag::FOG_DRIFT_CUT,
                format!(
                    "in {} cell steps of the run the droplets would have fallen or deposited \
                     out of their cell within the time step: their drift was cut to {} % of \
                     the content per step",
                    self.limited,
                    if self.second_order { 25 } else { 90 }
                ),
            )
        })
    }

    /// The gas around the droplets of a cell (C8): the closed mass
    /// fractions `y`, temperature, pressure, density and dissipation rate.
    fn surroundings(
        &self,
        y: &[f64],
        t: f64,
        p: f64,
        rho: f64,
        eps: f64,
    ) -> foehncraft_kernels::coagulation::CoagInput {
        let mix = ks::mixture(&self.species, y, t);
        let c = self.cfg.coagulation.clone().unwrap_or_default();
        foehncraft_kernels::coagulation::CoagInput {
            t,
            mu: mix.viscosity,
            rho_g: rho,
            rho_l: self.rho_l,
            lambda: mix.viscosity / p
                * (core::f64::consts::PI * ks::R * t / (2.0 * mix.molar_mass)).sqrt(),
            g: self.g,
            eps: if c.turbulent { eps.max(0.0) } else { 0.0 },
            brownian: c.brownian,
            factor: c.factor,
        }
    }

    /// The settings.
    pub fn config(&self) -> &FogSection {
        &self.cfg
    }

    /// Cells whose fog step was capped by `max_sub_steps` over the run.
    pub fn capped(&self) -> usize {
        self.capped
    }

    /// FOG002 when cells were capped.
    pub fn finding(&self) -> Option<Diagnostic> {
        (self.capped > 0).then(|| {
            Diagnostic::new(
                diag::FOG_SUBSTEPS,
                format!(
                    "the fog step used all {} sub-steps in {} cell steps of the run",
                    self.cfg.max_sub_steps, self.capped
                ),
            )
        })
    }

    /// h_i(T) (J/kg, the enthalpy of formation included) of species `i`.
    fn h(&self, i: usize, t: f64) -> f64 {
        let s = &self.species[i];
        s.h_over_rt(t) * ks::R * t / s.molar_mass
    }

    /// The points of the β-PDF of a cell (C7, D488) from its closed mass
    /// fractions `y`, temperature `t`, mean mixture fraction `xi` and
    /// segregation `seg`; `None` where the PDF is a delta (the cell mean
    /// serves). The state at a point ξ lies on the mixing line through the
    /// cell mean: every species moves by (ξ − ξ̃) dY/dξ of the streams (the
    /// vapour by that of the whole water, the fog liquid not at all: the
    /// liquid of a cell is taken the same at every ξ), the mixture enthalpy
    /// by (ξ − ξ̃) dh/dξ, and the temperature follows from the enthalpy
    /// (Newton). So the mean over the PDF is the cell mean, and what the
    /// cell holds beyond adiabatic mixing (latent heat, wall heat, fog
    /// liquid) is held at every point.
    fn pdf_cell(&self, ps: &PdfSetup, y: &[f64], t: f64, xi: f64, seg: f64) -> Option<PdfCell> {
        let q = bp::quadrature(xi, seg, ps.points);
        if q.n <= 1 {
            return None;
        }
        let n = y.len();
        let xi = xi.clamp(0.0, 1.0);
        let h0: f64 = (0..n).map(|i| y[i] * self.h(i, t)).sum();
        let mut pc = PdfCell {
            n: q.n,
            w: [0.0; bp::MAX_POINTS],
            t: [0.0; bp::MAX_POINTS],
            yv: [0.0; bp::MAX_POINTS],
            rest: [0.0; bp::MAX_POINTS],
            t0: t,
            yv0: y[self.iv],
        };
        let mut yj = [0.0; ks::MAX_SPECIES];
        for j in 0..q.n {
            let d = q.x[j] - xi;
            for i in 0..n {
                yj[i] = (y[i] + d * ps.dy[i]).max(0.0);
            }
            let hj = h0 + d * ps.dh;
            let mut tj = (t + d * ps.dt).clamp(150.0, 3000.0);
            for _ in 0..6 {
                let (mut f, mut fp) = (-hj, 0.0);
                for i in 0..n {
                    f += yj[i] * self.h(i, tj);
                    fp += yj[i] * self.species[i].cp(tj);
                }
                if !(fp > 0.0) {
                    break;
                }
                let step = f / fp;
                tj = (tj - step).clamp(100.0, 4000.0);
                if step.abs() < 1e-9 * tj {
                    break;
                }
            }
            pc.w[j] = q.w[j];
            pc.t[j] = tj;
            pc.yv[j] = y[self.iv] + d * ps.dy[self.iv];
            pc.rest[j] = (0..n)
                .filter(|&i| i != self.iv && !self.species[i].is_condensed())
                .map(|i| yj[i] / self.species[i].molar_mass)
                .sum();
        }
        Some(pc)
    }

    /// The fog step of the time step of size `dt` that ends at `time`: the
    /// sources of the species, the moments and the energy for the step.
    pub fn react(&mut self, fl: &mut crate::simplec::Flow, dt: f64, time: f64) -> Result<()> {
        // the leading BDF coefficient of the step (a step repeated after
        // a rejection keeps the step before it)
        if self.steps[0].0.is_finite() && (self.steps[0].0 - time).abs() <= 1e-9 * dt {
            self.steps[0] = (time, dt);
        } else {
            self.steps = [(time, dt), self.steps[0]];
        }
        let a0 = match self.steps[1] {
            (t1, h1) if self.second_order && t1.is_finite() && h1 > 0.0 => {
                crate::scalar::bdf(true, dt / h1)[0]
            }
            _ => 1.0,
        };
        let sc = fl.scalars.as_ref().context("scalars")?;
        let n = self.species.len();
        let nc = self.volume.len();
        let dev = fl.dev.as_mut();
        let t = sc.energy_temperature(dev)?;
        let mut y: Vec<Vec<f64>> = Vec::with_capacity(n);
        for f in &self.fields {
            y.push(sc.field_values(dev, f)?.context("a species field")?);
        }
        let nm = self.cfg.moments();
        let mut phi: Vec<Vec<f64>> = Vec::with_capacity(nm);
        for k in 0..nm {
            phi.push(
                sc.field_values(dev, &moment_field(k))?
                    .context("a fog moment field")?,
            );
        }
        // the nuclei (C6): per population all and free, then core, solute
        let np = self.cfg.nuclei.len();
        let mut nf: Vec<Vec<f64>> = Vec::new();
        if np > 0 {
            for n in &self.cfg.nuclei {
                for f in [nuclei_field(&n.name), free_field(&n.name)] {
                    nf.push(sc.field_values(dev, &f)?.context("a fog nuclei field")?);
                }
            }
            for f in [CORE_FIELD, SOLUTE_FIELD] {
                nf.push(sc.field_values(dev, f)?.context("a fog nuclei field")?);
            }
        }
        // the mixture fraction and its segregation (C7), and the sources of
        // a transported variance
        let mut mixing: Option<(Vec<f64>, Vec<f64>)> = None;
        let mut variance_src: Option<(Vec<f64>, Vec<f64>)> = None;
        if let Some(ps) = &self.pdf {
            let xi = sc
                .field_values(dev, MIXTURE_FIELD)?
                .context("the fog's mixture fraction field")?;
            let tu = fl
                .turbulence
                .as_ref()
                .context("[fog.turbulence] beta-pdf needs a turbulence model")?;
            let (k, eps) = tu.k_and_epsilon(dev)?;
            let nut = dev.download(tu.nu_t_buf())?;
            let g = crate::chemistry::table_flow::gradient(&fl.disc, &xi[..nc]);
            let g2: Vec<f64> = g
                .iter()
                .map(|v| {
                    let x = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
                    if x.is_finite() { x } else { 0.0 }
                })
                .collect();
            let dt_of = |c: usize| nut[c].max(0.0) / ps.sc_t;
            let var: Vec<f64> = if ps.transported {
                sc.field_values(dev, VARIANCE_FIELD)?
                    .context("the fog's variance field")?
            } else {
                (0..nc)
                    .map(|c| {
                        // a cell without turbulence (ε at its floor) has
                        // no variance
                        let tau = if eps[c] > 0.0 {
                            k[c].max(0.0) / eps[c]
                        } else {
                            0.0
                        };
                        let v = 2.0 / VARIANCE_C_D * dt_of(c) * tau * g2[c];
                        if v.is_finite() { v } else { 0.0 }
                    })
                    .collect()
            };
            let seg: Vec<f64> = (0..nc)
                .map(|c| {
                    let m = xi[c];
                    if m > 0.0 && m < 1.0 && var[c] > 0.0 {
                        (var[c] / (m * (1.0 - m))).clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                })
                .collect();
            if ps.transported {
                let su: Vec<f64> = (0..nc).map(|c| 2.0 * dt_of(c) * g2[c]).collect();
                let sp: Vec<f64> = (0..nc)
                    .map(|c| {
                        let r = -VARIANCE_C_D * eps[c].max(0.0) / k[c].max(1e-12);
                        if r.is_finite() { r } else { 0.0 }
                    })
                    .collect();
                variance_src = Some((su, sp));
            }
            mixing = Some((xi[..nc].to_vec(), seg));
        }
        let phys = fl.physics();
        let rho: Vec<f64> = (0..nc).map(|c| phys.rho_at(c)).collect();
        // the local absolute pressure of the all-speed form (C10); the
        // low-Mach forms take the thermodynamic pressure p₀
        let p_cell = fl.compressible_cell_pressure();
        // the turbulence the droplets merge and deposit in (C8)
        let shear = self.cfg.coagulation.as_ref().is_some_and(|c| c.turbulent);
        let eps = match fl.turbulence.as_ref().filter(|_| shear) {
            Some(tu) => Some(tu.k_and_epsilon(fl.dev.as_mut())?.1),
            None => None,
        };
        let walls = self.drift.as_ref().is_some_and(|d| d.turbulent());
        let layer = match fl.turbulence.as_ref().filter(|_| walls) {
            Some(tu) => Some(tu.wall_layer(fl.dev.as_mut())?),
            None => None,
        };
        let scale = |k: usize| NUMBER_SCALE * RADIUS_SCALE.powi(k as i32);
        let vscale = scale(3);
        use rayon::prelude::*;
        // the state of a cell: the closed mass fractions, the moments and
        // the nuclei per m³
        let cell = |c: usize| {
            let mut yc = [0.0; ks::MAX_SPECIES];
            let mut sum = 0.0;
            for j in 0..n - 1 {
                yc[j] = y[j][c].max(0.0);
                sum += yc[j];
            }
            yc[n - 1] = (1.0 - sum).max(0.0);
            let mut mu = [0.0; 2 * nk::MAX_NODES];
            for k in 0..nm {
                mu[k] = (phi[k][c] * rho[c] / scale(k)).max(0.0);
            }
            let mut nu = Nuclei::default();
            if np > 0 {
                for p in 0..np {
                    nu.total[p] = (nf[2 * p][c] * rho[c] / NUCLEI_SCALE).max(0.0);
                    nu.free[p] = (nf[2 * p + 1][c] * rho[c] / NUCLEI_SCALE).clamp(0.0, nu.total[p]);
                }
                nu.core = (nf[2 * np][c] * rho[c] / vscale).max(0.0);
                nu.solute = (nf[2 * np + 1][c] * rho[c] / vscale).max(0.0);
            }
            (yc, mu, nu)
        };
        // the droplets move and merge first (C8)
        let moved = if self.cfg.coagulation.is_some() || self.drift.is_some() {
            let mut drift = self.drift.take();
            let g = |c: usize, y: &[f64]| {
                let p = p_cell.as_ref().map_or(self.p0, |p| p[c]);
                let e = eps.as_ref().map_or(0.0, |e| e[c]);
                self.surroundings(y, t[c], p, rho[c], e)
            };
            let m = self.move_and_merge(
                drift.as_mut(),
                &cell,
                &g,
                (&t, &rho, &y),
                layer.as_deref(),
                &fl.disc,
                dt,
                time,
            );
            self.drift = drift;
            Some(m)
        } else {
            None
        };
        let out: Vec<CellStep> = (0..nc)
            .into_par_iter()
            .map(|c| {
                let (mut yc, mut mu, mut nu) = cell(c);
                if let Some(m) = &moved {
                    m.fractions(c, dt / (rho[c] * self.volume[c]), self.il, &mut yc[..n]);
                    (mu, nu) = (m.cells[c].mu, m.cells[c].nu);
                }
                let pc = match (&self.pdf, &mixing) {
                    (Some(ps), Some((xi, seg))) => self.pdf_cell(ps, &yc[..n], t[c], xi[c], seg[c]),
                    _ => None,
                };
                let p0 = p_cell.as_ref().map_or(self.p0, |p| p[c]);
                self.cell_step(&yc[..n], t[c], p0, rho[c], mu, nu, dt, pc.as_ref())
            })
            .collect();
        // the sources of the step
        let mut src = vec![vec![0.0; nc]; n - 1];
        let mut heat = vec![0.0; nc];
        let mut msrc = vec![vec![0.0; nc]; nm];
        let mut msp = vec![vec![0.0; nc]; nm];
        // the nuclei fields in the order of `nf`
        let nn = if np > 0 { 2 * np + 2 } else { 0 };
        let mut nsrc = vec![vec![0.0; nc]; nn];
        let mut nsp = vec![vec![0.0; nc]; nn];
        let (mut act, mut gone) = (Vec::new(), Vec::new());
        let mut row = Row {
            time,
            ..Default::default()
        };
        let (mut cond, mut lat, mut nuc) = (Vec::new(), Vec::new(), Vec::new());
        let (mut liq, mut num, mut water) = (Vec::new(), Vec::new(), Vec::new());
        let (mut pdf_j, mut mean_j) = (Vec::new(), Vec::new());
        // the handover to parcels (C3, D400): the droplets and per cell the
        // mass the gas gives up (kg/s)
        self.pending.clear();
        let mut sink: Vec<(u32, f64)> = Vec::new();
        let u = if self.cfg.handover_radius.is_some() {
            Some(fl.state()?.u)
        } else {
            None
        };
        for (c, o) in out.iter().enumerate() {
            let v = self.volume[c];
            if o.nhand > 0 {
                let uc = u.as_ref().map_or([0.0; 3], |u| u.get(c));
                let mut m = Vec::with_capacity(o.nhand);
                for &(w, _, ml) in &o.hand[..o.nhand] {
                    let d = foehncraft_particles::FogDrops {
                        cell: c as u32,
                        count: w * v,
                        mass: ml * v,
                        v: uc,
                        temp: o.t_end,
                    };
                    m.push(foehncraft_particles::fog_parcel(d.mass, d.count, self.rho_p).1);
                    self.pending.push(d);
                }
                sink.push((c as u32, exact(&m) / dt));
            }
            let dyv = o.dyv;
            // H2O → H2O(L): ΔY_l = −ΔY_v
            if self.iv < n - 1 {
                src[self.iv][c] = dyv / dt;
            }
            src[self.il][c] = -dyv / dt;
            let dh = -(self.h(self.iv, t[c]) * dyv - self.h(self.il, t[c]) * dyv);
            heat[c] = rho[c] * dh / dt;
            for k in 0..nm {
                let mut dphi = o.dmu[k] * scale(k) / rho[c];
                // the value the phase change starts from: after the drift
                // and the merging of the step (C8), whose change is an
                // explicit source (it is a part of what the cell holds)
                let mut from = phi[k][c];
                if let Some(m) = &moved {
                    let s = &m.cells[c];
                    let f = scale(k) / rho[c];
                    dphi += s.tied[k] * f;
                    msrc[k][c] = s.merged[k] * f / dt;
                    from += (s.merged[k] + dt / v * m.moment_flux(k, c)) * f;
                }
                if dphi < 0.0 && from > 0.0 {
                    // a sink: on the diagonal, as the part of φ it takes
                    // per Δt (Patankar). It takes only f/(1 − f) of the
                    // part f, half of a fog that evaporates whole; the
                    // exact rate of the nuclei below emptied such cells,
                    // and the next mixing re-nucleated 10⁴ times more
                    // droplets in the quench duct of 390d (C5): the
                    // residue serves as condensation sites
                    msp[k][c] = (dphi / from).max(-1.0) / dt;
                } else {
                    msrc[k][c] += dphi / dt;
                }
            }
            if np > 0 {
                let e = &o.nuclei;
                for j in 0..nn {
                    let new = if j < 2 * np {
                        let p = j / 2;
                        (if j % 2 == 0 { e.total[p] } else { e.free[p] }) * NUCLEI_SCALE / rho[c]
                    } else if j == 2 * np {
                        e.core * vscale / rho[c]
                    } else {
                        e.solute * vscale / rho[c]
                    };
                    // (after the drift of the step, C8)
                    let old = nf[j][c]
                        + moved
                            .as_ref()
                            .map_or(0.0, |m| m.nuclei_flux(j, np, c) * dt / (rho[c] * v));
                    let d = new - old;
                    if d < 0.0 && old > 0.0 {
                        nsp[j][c] = implicit_sink(d / old, a0, dt);
                    } else {
                        nsrc[j][c] = d / dt;
                    }
                }
            }
            act.push(o.activated * v / dt);
            gone.push(o.removed * v / dt);
            cond.push(-rho[c] * v * dyv / dt);
            lat.push(heat[c] * v);
            nuc.push(o.nucleated * v / dt);
            liq.push(rho[c] * v * y[self.il][c].max(0.0));
            water.push(rho[c] * v * (y[self.il][c].max(0.0) + yv_of(&y, self.iv, n, c)));
            num.push(phi[0][c].max(0.0) * rho[c] * v / NUMBER_SCALE);
            row.max_saturation = row.max_saturation.max(o.s0);
            if o.pdf {
                row.pdf_cells += 1;
                row.max_pdf_saturation = row.max_pdf_saturation.max(o.s_pdf);
            }
            pdf_j.push(o.j_pdf * v);
            mean_j.push(o.j_mean * v);
            row.sub_steps += u64::from(o.steps);
            if o.capped {
                row.capped_cells += 1;
            }
        }
        row.condensed_kg_s = exact(&cond);
        row.latent_w = exact(&lat);
        row.nucleated_s = exact(&nuc);
        row.liquid_kg = exact(&liq);
        row.number = exact(&num);
        row.water_kg = exact(&water);
        row.activated_s = exact(&act);
        row.removed_s = exact(&gone);
        row.pdf_nucleation_s = exact(&pdf_j);
        row.mean_nucleation_s = exact(&mean_j);
        row.handover_parcels = self.pending.len();
        row.handover_kg_s = exact(&sink.iter().map(|r| r.1).collect::<Vec<_>>());
        if let Some(m) = &moved {
            let lost: Vec<f64> = (0..nc)
                .map(|c| m.cells[c].lost * self.volume[c] / dt)
                .collect();
            row.merged_s = exact(&lost);
            for s in &m.cells {
                row.sub_steps += u64::from(s.steps);
                row.capped_cells += usize::from(s.capped);
            }
            if let Some(f) = &m.flux {
                [row.deposited_kg_s, row.deposited_s] = f.total;
                row.limited_cells = f.limited;
            }
        }
        self.capped += row.capped_cells;
        self.limited += row.limited_cells;
        // a step taken back and repeated replaces its row
        while self.rows.last().is_some_and(|r| r.time > time - 1e-9 * dt) {
            self.rows.pop();
        }
        self.rows.push(row);
        let sc = fl.scalars.as_mut().context("scalars")?;
        if self.reacting {
            // the reaction step that follows adds them to its own (C11)
            sc.set_phase_reaction(src, heat);
        } else {
            sc.set_reaction(fl.dev.as_mut(), src, heat)?;
        }
        for (k, (s, p)) in msrc.into_iter().zip(msp).enumerate() {
            sc.set_field_reaction(fl.dev.as_mut(), &moment_field(k), s, Some(p))?;
        }
        if np > 0 {
            let mut names = Vec::with_capacity(nn);
            for n in &self.cfg.nuclei {
                names.push(nuclei_field(&n.name));
                names.push(free_field(&n.name));
            }
            names.push(CORE_FIELD.to_string());
            names.push(SOLUTE_FIELD.to_string());
            for ((f, s), p) in names.iter().zip(nsrc).zip(nsp) {
                sc.set_field_reaction(fl.dev.as_mut(), f, s, Some(p))?;
            }
        }
        // the variance's production and dissipation, and the fields of the
        // PDF for the output (C7)
        if let Some((su, sp)) = variance_src {
            sc.set_field_reaction(fl.dev.as_mut(), VARIANCE_FIELD, su, Some(sp))?;
        }
        let mut fields = Vec::new();
        if let Some((_, seg)) = mixing {
            let mut s_pdf = Vec::with_capacity(nc);
            let mut j_pdf = Vec::with_capacity(nc);
            let mut j_mean = Vec::with_capacity(nc);
            for o in &out {
                s_pdf.push(if o.pdf { o.s_pdf } else { o.s0 });
                j_pdf.push(o.j_pdf);
                j_mean.push(o.j_mean);
            }
            fields = vec![
                ("fog_segregation".to_string(), seg),
                ("fog_pdf_saturation".to_string(), s_pdf),
                ("fog_pdf_nucleation".to_string(), j_pdf),
                ("fog_mean_nucleation".to_string(), j_mean),
            ];
        }
        if let Some(m) = moved {
            if self.cfg.coagulation.is_some() {
                let r = m.cells.iter().map(|s| s.lost / dt).collect();
                fields.push(("fog_merging_rate".to_string(), r));
            }
            if let (Some(f), Some(d)) = (m.flux, &self.drift) {
                let mut drift = Vec::with_capacity(n - 1 + nm + nn);
                let to = |v: &[f64], s: f64| v.iter().map(|x| x * s).collect::<Vec<f64>>();
                for (name, v) in self.fields.iter().zip(&f.species) {
                    drift.push((name.clone(), v.clone()));
                }
                for (k, v) in f.moments.iter().enumerate() {
                    drift.push((moment_field(k), to(v, scale(k))));
                }
                if np > 0 {
                    for (p, v) in self.cfg.nuclei.iter().zip(&f.active) {
                        drift.push((nuclei_field(&p.name), to(v, NUCLEI_SCALE)));
                    }
                    drift.push((CORE_FIELD.to_string(), to(&f.core, vscale)));
                    drift.push((SOLUTE_FIELD.to_string(), to(&f.solute, vscale)));
                }
                let deposit: Vec<(u32, f64)> = f
                    .deposit
                    .iter()
                    .enumerate()
                    .filter(|r| *r.1 > 0.0)
                    .map(|(c, m)| (c as u32, *m))
                    .collect();
                if d.config().settling {
                    fields.push(("fog_fall_speed".to_string(), f.fall));
                }
                if d.deposits() {
                    let [rate, sum] = d.wall_fields(&fl.disc);
                    fields.push(("fog_deposition_rate".to_string(), rate));
                    fields.push(("fog_deposited".to_string(), sum));
                }
                // (the handover's rows are part of the continuity's sink)
                let rows: Vec<(u32, f64)> =
                    sink.iter().chain(&deposit).map(|&(c, m)| (c, -m)).collect();
                sc.set_fog_sink(
                    fl.dev.as_mut(),
                    Some(crate::scalar::FogSink {
                        field: self.liquid_field.clone(),
                        rows: sink,
                        deposit,
                        drift,
                        heat: f.heat,
                    }),
                )?;
                if !fields.is_empty() {
                    fl.phys.fog_fields = Some(std::sync::Arc::new(fields));
                }
                return fl.set_fog_mass(
                    (d.deposits() || self.cfg.handover_radius.is_some()).then_some(rows),
                );
            }
        }
        if !fields.is_empty() {
            fl.phys.fog_fields = Some(std::sync::Arc::new(fields));
        }
        if self.cfg.handover_radius.is_some() {
            let on = !sink.is_empty();
            sc.set_fog_sink(
                fl.dev.as_mut(),
                on.then(|| crate::scalar::FogSink {
                    field: self.liquid_field.clone(),
                    rows: sink.clone(),
                    ..Default::default()
                }),
            )?;
            fl.set_fog_mass(on.then(|| sink.iter().map(|&(c, m)| (c, -m)).collect()))?;
        }
        Ok(())
    }

    /// The droplets of all cells move over the faces (`drift`) and merge
    /// (C8), before the nucleation and growth of the step: from the state
    /// `cell` of each cell (mass fractions, moments, nuclei), its gas `gas`
    /// and the temperature, density and transported mass fractions `f`.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn move_and_merge(
        &self,
        drift: Option<&mut crate::fog_drift::Drift>,
        cell: &(dyn Fn(usize) -> ([f64; ks::MAX_SPECIES], [f64; 2 * nk::MAX_NODES], Nuclei) + Sync),
        gas: &(dyn Fn(usize, &[f64]) -> foehncraft_kernels::coagulation::CoagInput + Sync),
        f: (&[f64], &[f64], &[Vec<f64>]),
        layer: Option<&[[f64; 2]]>,
        disc: &foehncraft_fv::disc::Discretisation,
        dt: f64,
        time: f64,
    ) -> Moved {
        use rayon::prelude::*;
        let (t, rho, y) = f;
        let nc = rho.len();
        let nm = self.cfg.moments();
        let np = self.cfg.nuclei.len();
        let nodes = self.cfg.nodes;
        let n = self.species.len();
        let start: Vec<(crate::fog_drift::Droplets, [f64; 2 * nk::MAX_NODES])> = (0..nc)
            .into_par_iter()
            .map(|c| {
                let (yc, raw, mut nu) = cell(c);
                let liquid = rho[c] * yc[self.il];
                let mu = realisable(self.tie_liquid(raw, liquid), nm, nodes);
                nu.tie(mu[0], np);
                let mut tied = [0.0; 2 * nk::MAX_NODES];
                for k in 0..nm {
                    tied[k] = mu[k] - raw[k];
                }
                let d = crate::fog_drift::Droplets {
                    mu,
                    nu,
                    liquid,
                    t: t[c],
                    gas: gas(c, &yc[..n]),
                };
                (d, tied)
            })
            .collect();
        let flux = drift.map(|d| {
            let cells: Vec<_> = start.iter().map(|s| s.0).collect();
            let sens = |i: usize, t: f64| crate::scalar::species_sensible(&self.species[i], t);
            d.step(
                disc, &cells, y, self.il, nm, nodes, np, layer, dt, time, &sens,
            )
        });
        let cells = start
            .par_iter()
            .enumerate()
            .map(|(c, (d, tied))| {
                let mut o = MovedCell {
                    mu: d.mu,
                    nu: d.nu,
                    tied: *tied,
                    ..Default::default()
                };
                if let Some(x) = &flux {
                    let h = dt / self.volume[c];
                    for k in 0..nm {
                        o.mu[k] = (o.mu[k] + h * x.moments[k][c]).max(0.0);
                    }
                    for p in 0..np {
                        o.nu.total[p] = (o.nu.total[p] + h * x.active[p][c]).max(o.nu.free[p]);
                    }
                    if np > 0 {
                        o.nu.core = (o.nu.core + h * x.core[c]).max(0.0);
                        o.nu.solute = (o.nu.solute + h * x.solute[c]).max(0.0);
                    }
                    let l = (d.liquid + h * (x.species[self.il][c] - x.deposit[c])).max(0.0);
                    let mu = realisable(self.tie_liquid(o.mu, l), nm, nodes);
                    for k in 0..nm {
                        o.tied[k] += mu[k] - o.mu[k];
                    }
                    o.mu = mu;
                }
                if self.cfg.coagulation.is_some() {
                    let before = o.mu;
                    (o.lost, o.steps, o.capped) = crate::fog_drift::coagulate(
                        &d.gas,
                        &mut o.mu,
                        nm,
                        nodes,
                        &mut o.nu,
                        np,
                        dt,
                        self.cfg.max_sub_steps,
                    );
                    for k in 0..nm {
                        o.merged[k] = o.mu[k] - before[k];
                    }
                }
                o
            })
            .collect();
        Moved { flux, cells }
    }

    /// The moments `mu` per m³ with their liquid set to `liquid` (kg/m³):
    /// the liquid is carried once (C5), as the species H2O(L); see
    /// [`tie_moments`].
    fn tie_liquid(&self, mu: [f64; 2 * nk::MAX_NODES], liquid: f64) -> [f64; 2 * nk::MAX_NODES] {
        let vol = 4.0 / 3.0 * core::f64::consts::PI * self.rho_l;
        tie_moments(mu, self.cfg.moments(), self.cfg.nodes, liquid / vol)
    }

    /// Books what the walls took in the step (C8): the mass and the
    /// enthalpy `heat` (W, ≤ 0; [`Fog::deposition_enthalpy`]) of the
    /// deposited liquid. From the first state on (zero), so that the
    /// accounts of the run keep one shape.
    pub(crate) fn book(&self, r: &mut crate::balance::Rates, fl: &crate::simplec::Flow, heat: f64) {
        use crate::balance::{Account, StepRule, Term, TermKind, names};
        if !self.drift.as_ref().is_some_and(|d| d.deposits()) {
            return;
        }
        let rows = fl.scalars.as_ref().and_then(|s| s.fog_sink());
        let mass = rows.map_or(0.0, |s| {
            exact(&s.deposit.iter().map(|r| -r.1).collect::<Vec<_>>())
        });
        let mut m = Account::new(names::MASS, "kg");
        m.terms
            .push(Term::volume(names::FOG_DEPOSITION, TermKind::Source, mass).rule(StepRule::End));
        r.book(m);
        let mut th = Account::new(names::THERMAL, "J");
        th.terms.push(
            Term::volume(names::FOG_DEPOSITION_ENTHALPY, TermKind::Source, heat)
                .rule(StepRule::End),
        );
        r.book(th);
    }

    /// The enthalpy (W, ≤ 0) of the liquid the walls took in the step, at
    /// the current temperature, as the energy equation of the gas sees it.
    pub(crate) fn deposition_enthalpy(&self, fl: &mut crate::simplec::Flow) -> Result<f64> {
        if !self.drift.as_ref().is_some_and(|d| d.deposits()) {
            return Ok(0.0);
        }
        Ok(match fl.scalars.as_ref() {
            Some(sc) => {
                let t = sc.energy_temperature(fl.dev.as_mut())?;
                sc.energy_fog_deposition(&t).unwrap_or(0.0)
            }
            None => 0.0,
        })
    }

    /// True with `[fog] handover_radius` (C3, D400).
    pub fn hands_over(&self) -> bool {
        self.cfg.handover_radius.is_some()
    }

    /// Hands the droplets of the step just taken over to the parcels of
    /// `sp` (C3, D400), born at `time`: the books of the handover and the
    /// enthalpy (W) the gas gave up with their liquid as its energy
    /// equation sees it.
    pub fn hand_over(
        &mut self,
        sp: &mut foehncraft_particles::Spray,
        env: &foehncraft_particles::Env,
        time: f64,
        fl: &mut crate::simplec::Flow,
    ) -> Result<(foehncraft_particles::FogBooks, f64)> {
        let (_, books) = sp.adopt(env, time, &self.pending);
        self.pending.clear();
        let energy = match fl.scalars.as_ref() {
            Some(sc) if sc.fog_sink().is_some() => {
                let t = sc.energy_temperature(fl.dev.as_mut())?;
                sc.energy_fog_total(&t).unwrap_or(0.0)
            }
            _ => 0.0,
        };
        Ok((books, energy))
    }

    /// The mass (kg/s, ≤ 0) the gas gave up to the handover of the step.
    pub fn handover_mass(fl: &crate::simplec::Flow) -> f64 {
        // (the continuity's rows hold the deposition of C8 too)
        fl.scalars
            .as_ref()
            .and_then(|s| s.fog_sink())
            .map_or(0.0, |s| {
                exact(&s.rows.iter().map(|x| -x.1).collect::<Vec<_>>())
            })
    }

    /// The fog step of one cell over `dt` from the mass fractions `y`
    /// (closed, all species), temperature `t`, density `rho` and moments
    /// `mu` (per m³).
    #[allow(clippy::too_many_arguments)]
    fn cell_step(
        &self,
        y: &[f64],
        t: f64,
        p0: f64,
        rho: f64,
        mu: [f64; 2 * nk::MAX_NODES],
        nu: Nuclei,
        dt: f64,
        pdf: Option<&PdfCell>,
    ) -> CellStep {
        let nm = self.cfg.moments();
        let np = self.cfg.nuclei.len();
        let rho_l = self.rho_l;
        let vol = 4.0 / 3.0 * core::f64::consts::PI * rho_l;
        // the liquid is carried once (C5): the species H2O(L) holds it (its
        // books are those of the first law), so the transported moments,
        // which the transport limits on their own, are scaled to it
        let start = self.tie_liquid(mu, rho * y[self.il].max(0.0));
        // the transported moments of a cell need not be a realisable set
        // (each is limited on its own); the step starts from the nearest
        // one, and the difference is part of the step's source
        let mut st = CellState {
            t,
            yv: y[self.iv],
            yl: y[self.il],
            mu: realisable(start, nm, self.cfg.nodes),
        };
        let mut nu = nu;
        let mut yy = [0.0; ks::MAX_SPECIES];
        yy[..y.len()].copy_from_slice(y);
        let mix = ks::mixture(&self.species, &yy[..y.len()], t);
        let cp = mix.cp;
        let sp_v = &self.species[self.iv];
        // the moles of the rest of the gas per kg (no liquid)
        let rest: f64 = (0..y.len())
            .filter(|&i| i != self.iv && !self.species[i].is_condensed())
            .map(|i| y[i] / self.species[i].molar_mass)
            .sum();
        let pv = |yv: f64| {
            let nv = yv.max(0.0) / sp_v.molar_mass;
            if nv + rest > 0.0 {
                p0 * nv / (nv + rest)
            } else {
                0.0
            }
        };
        // the vapour fraction of saturation at T (same rest of the gas)
        let ysat = |t: f64| {
            let x = (self.liquid.saturation_pressure(t) / p0).min(0.999);
            // X_v = n_v/(n_v + rest) → n_v = X rest/(1 − X)
            x * rest / (1.0 - x) * sp_v.molar_mass
        };
        let latent = |t: f64| self.h(self.iv, t) - self.h(self.il, t);
        // the supersaturated excess (mass fraction; negative: the vapour
        // the gas can still take up): with a carrier gas the vapour above
        // saturation at T, in a pure vapour (C10) the liquid whose latent
        // heat lifts T to the saturation temperature of the pressure
        let pure = !(rest > 0.0);
        let t_sat = if pure {
            self.liquid.saturation_temperature(p0)
        } else {
            0.0
        };
        let excess = |st: &CellState| -> f64 {
            if pure {
                cp * (t_sat - st.t) / latent(st.t)
            } else {
                st.yv - ysat(st.t)
            }
        };
        let mut out = CellStep {
            s0: pv(st.yv) / self.liquid.saturation_pressure(t),
            ..Default::default()
        };
        nu.tie(st.mu[0], np);
        // the gas: conductivity, vapour diffusivity, mean free path
        let k_g = mix.conductivity;
        let air = self
            .species
            .iter()
            .enumerate()
            .filter(|(i, s)| *i != self.iv && !s.is_condensed())
            .max_by(|a, b| {
                (y[a.0] / a.1.molar_mass)
                    .partial_cmp(&(y[b.0] / b.1.molar_mass))
                    .unwrap_or(core::cmp::Ordering::Equal)
            })
            .map(|(_, s)| *s);
        let diff = match air {
            Some(a) => ks::binary_diffusion(sp_v, &a, t, p0),
            None => 2.5e-5,
        };
        let lambda = mix.viscosity / p0
            * (core::f64::consts::PI * ks::R * t / (2.0 * mix.molar_mass)).sqrt();
        let growth_law = match self.growth {
            Growth::DropletTemperature => nk::law::DROPLET_TEMPERATURE,
            _ => nk::law::MASON,
        };
        let model = match self.cfg.nucleation {
            Nucleation::SelfConsistent => nk::model::SELF_CONSISTENT,
            Nucleation::Classical => nk::model::CLASSICAL,
            Nucleation::None => 0,
        };
        let input = |st: &CellState, nu: &Nuclei| {
            let (core, solute) = if st.mu[0] > 0.0 {
                (nu.core / st.mu[0], nu.solute / st.mu[0])
            } else {
                (0.0, 0.0)
            };
            nk::FogInput {
                liquid: self.liquid,
                t: st.t,
                p_v: pv(st.yv),
                p_sat: self.liquid.saturation_pressure(st.t),
                sigma: self.liquid.surface_tension(st.t),
                rho_l,
                m_v: sp_v.molar_mass,
                latent: latent(st.t),
                k_g,
                diff,
                lambda,
                model: if model == 0 {
                    nk::model::CLASSICAL
                } else {
                    model
                },
                factor: if model == 0 { 0.0 } else { self.cfg.factor },
                core,
                solute,
                p: p0,
                law: growth_law,
                gamma: if self.non_isothermal {
                    let cpv = sp_v.cp(st.t);
                    let rv = ks::R / sp_v.molar_mass;
                    cpv / (cpv - rv)
                } else {
                    0.0
                },
            }
        };
        // the points of the β-PDF at the state of a sub-step (C7): every
        // point moves with the change of the cell mean since the start
        let points = |st: &CellState, nu: &Nuclei, pts: &mut [Pt; bp::MAX_POINTS]| -> usize {
            let Some(pc) = pdf else {
                return 0;
            };
            let base = input(st, nu);
            let (dtm, dym) = (st.t - pc.t0, st.yv - pc.yv0);
            for j in 0..pc.n {
                let tj = (pc.t[j] + dtm).max(100.0);
                let yv = (pc.yv[j] + dym).max(0.0);
                let nv = yv / sp_v.molar_mass;
                let pv = if nv + pc.rest[j] > 0.0 {
                    p0 * nv / (nv + pc.rest[j])
                } else {
                    0.0
                };
                let psat = self.liquid.saturation_pressure(tj);
                pts[j] = Pt {
                    w: pc.w[j],
                    inp: nk::FogInput {
                        t: tj,
                        p_v: pv,
                        p_sat: psat,
                        sigma: self.liquid.surface_tension(tj),
                        ..base
                    },
                    s: if psat > 0.0 { pv / psat } else { 0.0 },
                };
            }
            pc.n
        };
        let blank = Pt {
            w: 0.0,
            inp: input(&st, &nu),
            s: 0.0,
        };
        let mut pts = [blank; bp::MAX_POINTS];
        // the PDF at the start of the step, for the output (C7)
        if pdf.is_some() {
            let k = points(&st, &nu, &mut pts);
            out.pdf = true;
            out.s_pdf = pts[..k].iter().map(|p| p.w * p.s).sum();
            if model != 0 && pdf_birth_radius(&input(&st, &nu)).is_some() {
                // the rate of the droplets the cell keeps
                out.j_pdf = pts[..k]
                    .iter()
                    .map(|p| p.w * nk::nucleation(&p.inp).j)
                    .sum();
            }
            if model != 0 {
                out.j_mean = nk::nucleation(&input(&st, &nu)).j;
            }
        }
        let mut left = dt;
        let mut steps = 0u32;
        while left > 1e-14 * dt {
            if steps as usize >= self.cfg.max_sub_steps {
                out.capped = true;
                break;
            }
            steps += 1;
            let mut npts = points(&st, &nu, &mut pts);
            // the activation of nuclei at the saturation of the sub-step
            // (C6): an event, the new droplets at their critical radius
            if np > 0 {
                let born = self.activate(
                    &mut st,
                    &mut nu,
                    rho,
                    vol,
                    &input,
                    &excess,
                    &latent,
                    cp,
                    &pts[..npts],
                );
                out.activated += born;
                if born > 0.0 && npts > 0 {
                    npts = points(&st, &nu, &mut pts);
                }
            }
            let pp = &pts[..npts];
            let inp = input(&st, &nu);
            // each node is one droplet size: it moves along the radius at
            // its own growth rate, and the moments of the moved nodes and
            // of the newborns are the new set (C8). Sources of the moments
            // (k μ_{k−1} G) are their first order in time only: a newborn of
            // 1 nm grows many times over in a sub-step and a small droplet
            // under its critical size is gone in one, and the set broke
            let q = nk::quadrature(&st.mu[..nm], self.cfg.nodes);
            let mut g = [0.0; nk::MAX_NODES];
            for i in 0..q.n {
                g[i] = nk::growth(&inp, q.r[i]);
            }
            // the newborns (1/(m³ s)) and their radius: they grow within
            // the sub-step like all others, from the moment of their birth
            let (j, rb) = if npts > 0 {
                pdf_births(&inp, pp)
            } else if model != 0 {
                let nuc = nk::nucleation(&inp);
                (nuc.j, nk::BIRTH_RADIUS * nuc.r_crit)
            } else {
                (0.0, 0.0)
            };
            let young = if j > 0.0 {
                Newborns::of(&inp, j, rb)
            } else {
                Newborns::default()
            };
            // the vapour rate at the start (kg/(m³ s), + condensing)
            let m3: f64 = (0..q.n)
                .map(|i| 3.0 * q.w[i] * q.r[i] * q.r[i] * g[i])
                .sum();
            let mdot = vol * (m3 + young.j * young.r[0].powi(3));
            if !(young.j > 0.0) && g[..q.n].iter().all(|g| *g == 0.0) {
                break;
            }
            // a condensing rate with no supersaturated excess to take
            // changes nothing for the rest of the step: stop. Over the PDF
            // (C7) the pockets of a saturated cell keep nucleating, so its
            // sub-steps would otherwise run out at `max_sub_steps` doing
            // nothing
            if mdot > 0.0 && !(excess(&st) > 0.0) {
                break;
            }
            // the sub-step: the number density at most doubles, the
            // droplets grow as in `longest`,
            let mut h = left.min(longest(&q, &g, inp.lambda));
            if young.j > 0.0 && st.mu[0] > 0.0 {
                h = h.min(st.mu[0] / young.j);
            }
            // the gas answers what the droplets take: `room` is the liquid
            // (kg/m³) that brings it to saturation, by the vapour it loses
            // AND by the latent heat, which in warm fog closes the gap five
            // to ten times sooner than the vapour alone; `unit` the liquid
            // that moves ln S by one
            let d = 1e-6 * st.yv.max(1e-6);
            let mut next = st;
            next.yv -= d;
            next.t += d * latent(st.t) / cp;
            let ins = input(&next, &nu);
            let closed = (excess(&st) - excess(&next)) / d;
            let room = rho * excess(&st) / closed.max(1.0);
            let dln = (inp.p_v * ins.p_sat / (inp.p_sat * ins.p_v)).ln();
            let unit = rho * d / dln.max(1e-12);
            // so all growth rates fall together as the liquid forms: G_i −
            // b_i Δm, a linear system the sub-step solves exactly (else
            // the gas swings about its saturation for ever)
            let mut b = [0.0; nk::MAX_NODES];
            for i in 0..q.n {
                b[i] = (g[i] - nk::growth(&ins, q.r[i])) / (rho * d);
            }
            let sum = |x: &[f64; nk::MAX_NODES]| -> f64 {
                (0..q.n)
                    .map(|i| 3.0 * vol * q.w[i] * q.r[i] * q.r[i] * x[i])
                    .sum()
            };
            let (rate, damp) = (sum(&g), sum(&b).max(0.0));
            let path = |h: f64| {
                // ∫ Δm dt over the sub-step, Δm = rate (1 − e^(−damp t))/damp
                let z = damp * h;
                let part = if z > 1e-3 {
                    (z + (-z).exp_m1()) / (z * z)
                } else {
                    0.5 - z / 6.0
                };
                let m = rate * h * h * part;
                let mut x = [0.0; nk::MAX_NODES];
                for i in 0..q.n {
                    x[i] = g[i] * h - b[i] * m;
                }
                x
            };
            // the liquid moves by at most a fifth of the way to saturation
            // or what moves S by 2 % (droplets that evaporate stop at the
            // saturation of their own curvature, exp(a/r) > 1: a gas that
            // passes S = 1 on its way there has that far to go still), and
            // falls by at most half, unless what is left of it is nothing
            // to the vapour
            let take = (0.2 * room).max(0.02 * unit);
            let mut give = (0.2 * room.abs()).max(0.02 * unit);
            let big = q.r[..q.n].iter().fold(0.0f64, |a, r| a.max(*r));
            if !pure && big > 0.0 {
                give = give.max(0.2 * unit * (nk::kelvin_length(&inp) / big).min(1.0));
            }
            let held = rho * st.yl.max(0.0);
            if held > 0.05 * give {
                give = give.min(0.5 * held);
            }
            let floor = if np > 0 { 0.5 } else { 0.0 };
            let mut moved = Sizes::of(&q, &path(h), floor);
            let mut fresh = young.after(h);
            let mut dm = vol * (moved.gain + fresh[3]);
            for _ in 0..400 {
                // the nucleation rate falls by orders of magnitude while
                // the vapour loses a fifth of its excess: a tenth of that
                // as long as the newborns count
                let most = if fresh[0] > BURST * st.mu[0] {
                    BURST_TAKE * room
                } else {
                    take
                };
                if dm <= most && -dm <= give {
                    break;
                }
                h *= 0.8;
                moved = Sizes::of(&q, &path(h), floor);
                fresh = young.after(h);
                dm = vol * (moved.gain + fresh[3]);
            }
            if h <= 0.0 {
                break;
            }
            // at most the liquid there is
            dm = dm.max(-held);
            let mut mu = [0.0; 2 * nk::MAX_NODES];
            nk::moments_of(&moved.q, &mut mu[..nm]);
            for k in 0..nm {
                mu[k] += fresh[k];
            }
            st.mu = mu;
            out.removed += moved.lost;
            st.yv -= dm / rho;
            st.yl = (st.yl + dm / rho).max(0.0);
            st.t += dm * latent(st.t) / (rho * cp);
            out.dyv -= dm / rho;
            out.nucleated += fresh[0];
            // the radii within their bounds, the liquid that of the gas
            st.mu = realisable(self.tie_liquid(st.mu, rho * st.yl), nm, self.cfg.nodes);
            left -= h;
        }
        // nodes that shrank below their critical size in a sub-saturated
        // gas fall back (C5, C6): droplets on nuclei to free nuclei,
        // homogeneous droplets away; their liquid goes back to vapour
        let inp = input(&st, &nu);
        let removed = self.fall_back(&mut st, &mut nu, rho, vol, &inp);
        if removed.1 > 0.0 {
            st.yv += removed.1;
            st.t -= removed.1 * latent(st.t) / cp;
            out.dyv += removed.1;
            out.removed += removed.0;
        }
        // the handover to parcels (C3, D400): every node above the radius
        // leaves the fog whole, at most with the liquid the cell holds
        if let Some(rh) = self.cfg.handover_radius {
            let mu0 = st.mu[0];
            let (hand, n) = handover_nodes(&mut st.mu, nm, self.cfg.nodes, rh, vol, rho, st.yl);
            for hd in &hand[..n] {
                nu.take(hd.0, mu0, np, false);
            }
            out.hand = hand;
            out.nhand = n;
        }
        nu.tie(st.mu[0], np);
        out.nuclei = nu;
        out.t_end = st.t;
        for k in 0..nm {
            out.dmu[k] = st.mu[k] - mu[k];
        }
        out.steps = steps;
        out
    }

    /// The activation of the free nuclei of a cell at its saturation
    /// (C6). Of a population with all nuclei n and free ones n_f per m³,
    /// the activated ones are the largest (they activate first), so the
    /// free ones are those below the radius where the log-normal holds
    /// the fraction n_f/n; at the saturation S the nuclei above r_d(S)
    /// are activated (κ-Köhler, or Fletcher for insoluble ones), so
    /// n_f − n F(r_d) of them activate now, with the mean dry volume of
    /// the slice between r_d and the top of the free ones. They are born
    /// at 1.05 times their critical radius (soluble) or at the larger of
    /// 1.05 times their own radius and of r* (insoluble), with the water
    /// of that drop taken from the supersaturated excess (fewer of them
    /// when it does not hold it). Returns the droplets born per m³.
    #[allow(clippy::too_many_arguments)]
    fn activate(
        &self,
        st: &mut CellState,
        nu: &mut Nuclei,
        rho: f64,
        vol: f64,
        input: &dyn Fn(&CellState, &Nuclei) -> nk::FogInput,
        excess: &dyn Fn(&CellState) -> f64,
        latent: &dyn Fn(f64) -> f64,
        cp: f64,
        pts: &[Pt],
    ) -> f64 {
        let inp = input(st, nu);
        let s = if inp.p_sat > 0.0 {
            inp.p_v / inp.p_sat
        } else {
            0.0
        };
        // over the β-PDF (C7): the nuclei activate in the pockets above
        // their critical saturation, but the new droplets grow at the
        // cell mean and take their water from its supersaturated excess,
        // so a sub-saturated cell activates none (its pockets' droplets
        // would evaporate as they mix out)
        if !(s > 1.0) || (!pts.is_empty() && !pts.iter().any(|p| p.s > 1.0)) {
            return 0.0;
        }
        let a = nk::kelvin_length(&inp);
        let nm = self.cfg.moments();
        let mut born = 0.0;
        for (p, pop) in self.cfg.nuclei.iter().enumerate() {
            let (n, nf) = (nu.total[p], nu.free[p]);
            if !(nf > 0.0) || !(n > 0.0) {
                continue;
            }
            let d = pop.distribution();
            let dry = |inp: &nk::FogInput, s: f64| {
                if pop.kappa > 0.0 {
                    nk::kohler_dry_radius(nk::kelvin_length(inp), pop.kappa, s)
                } else {
                    nk::fletcher_dry_radius(inp, pop.cos_contact())
                }
            };
            let (rd, below) = if pts.is_empty() {
                let rd = if pop.kappa > 0.0 {
                    nk::kohler_dry_radius(a, pop.kappa, s)
                } else {
                    nk::fletcher_dry_radius(&inp, pop.cos_contact())
                };
                if rd == f64::INFINITY {
                    continue;
                }
                (rd, d.below(rd, 0))
            } else {
                // the fraction of the population not activated, over the
                // PDF, and the radius below which the log-normal holds it
                let f: f64 = pts
                    .iter()
                    .map(|q| {
                        let r = if q.s > 1.0 {
                            dry(&q.inp, q.s)
                        } else {
                            f64::INFINITY
                        };
                        q.w * if r == f64::INFINITY {
                            1.0
                        } else {
                            d.below(r, 0)
                        }
                    })
                    .sum();
                let f = f.clamp(0.0, 1.0);
                if f >= 1.0 {
                    continue;
                }
                (d.radius_at(f), f)
            };
            let mut new = nf - n * below;
            if !(new > 1e-12 * n) {
                continue;
            }
            let top = d.radius_at(nf / n);
            let r3 = d.mean_r3_between(rd, top);
            let rb = if pop.kappa > 0.0 {
                let (rc, _) = nk::kohler_critical(a, pop.kappa * r3);
                (nk::BIRTH_RADIUS * rc).max(nk::BIRTH_RADIUS * cbrt(r3))
            } else {
                (nk::BIRTH_RADIUS * cbrt(r3)).max(nk::BIRTH_RADIUS * a / ln(s))
            }
            .clamp(NODE_RADIUS_MIN, NODE_RADIUS_MAX);
            // the water of the new drops, from the supersaturated excess
            let excess = (rho * excess(st)).max(0.0);
            let per = vol * rb * rb * rb;
            if new * per > excess {
                new = excess / per;
            }
            if !(new > 0.0) {
                continue;
            }
            let dm = new * per;
            for k in 0..nm {
                st.mu[k] += new * nk_pow(rb, k);
            }
            st.yv -= dm / rho;
            st.yl += dm / rho;
            st.t += dm * latent(st.t) / (rho * cp);
            nu.free[p] = (nf - new).max(0.0);
            nu.core += new * r3;
            nu.solute += new * pop.kappa * r3;
            born += new;
        }
        if born > 0.0 {
            st.mu = realisable(st.mu, nm, self.cfg.nodes);
        }
        born
    }

    /// The nodes of a cell that fall back (C5, C6): in a sub-saturated
    /// gas, a node that shrinks (G < 0) below the larger of the critical
    /// radius of κ-Köhler theory for the mean solute of a droplet, 1.05
    /// times its mean core and 1 nm leaves the fog (a growing droplet
    /// never does): its nuclei are free again and its liquid goes back
    /// to vapour. QMOM itself has no flux through r = 0, so without this
    /// an evaporating fog keeps its number in ever smaller nodes. Returns
    /// (droplets removed, liquid mass fraction given back).
    fn fall_back(
        &self,
        st: &mut CellState,
        nu: &mut Nuclei,
        rho: f64,
        vol: f64,
        inp: &nk::FogInput,
    ) -> (f64, f64) {
        let nm = self.cfg.moments();
        let np = self.cfg.nuclei.len();
        if !(st.mu[0] > 0.0) {
            return (0.0, 0.0);
        }
        let q = nk::quadrature(&st.mu[..nm], self.cfg.nodes);
        // (also with the β-PDF of C7: the droplets grow and shrink at the
        // cell mean)
        let s = if inp.p_sat > 0.0 {
            inp.p_v / inp.p_sat
        } else {
            0.0
        };
        let grows = |r: f64| -> f64 { nk::growth(inp, r) };
        let a = nk::kelvin_length(inp);
        let (rc, _) = nk::kohler_critical(a, inp.solute);
        // only in a sub-saturated gas: at S > 1 a cluster below r* is a
        // part of the nucleation rate (and the latent heat of the step
        // lifts r* above the newest droplets, which grow again)
        let sub = s < 1.0;
        let floor = rc.max(nk::BIRTH_RADIUS * cbrt(inp.core.max(0.0))).max(1e-9);
        let mut keep = nk::Quadrature::default();
        let (mut w_out, mut m_out) = (0.0, 0.0);
        for i in 0..q.n {
            let r = q.r[i];
            let out = sub && r < floor && grows(r) < 0.0;
            if out && q.w[i] > 0.0 {
                w_out += q.w[i];
                m_out += vol * q.w[i] * r * r * r;
            } else {
                keep.r[keep.n] = r;
                keep.w[keep.n] = q.w[i];
                keep.n += 1;
            }
        }
        if w_out <= 0.0 {
            return (0.0, 0.0);
        }
        let mu0 = st.mu[0];
        nu.take(w_out, mu0, np, true);
        let mut m = [0.0; 2 * nk::MAX_NODES];
        nk::moments_of(&keep, &mut m[..nm]);
        st.mu = m;
        let dy = (m_out / rho).min(st.yl.max(0.0));
        let dy = if keep.n == 0 { st.yl.max(0.0) } else { dy };
        st.yl -= dy;
        (w_out, dy)
    }

    /// The header of `fog.csv`.
    pub fn csv_head() -> &'static str {
        "time,condensed_kg_s,latent_w,nucleated_s,liquid_kg,number,max_saturation,capped_cells,sub_steps,handover_kg_s,handover_parcels,water_kg,activated_s,removed_s,pdf_cells,max_pdf_saturation,pdf_nucleation_s,mean_nucleation_s,merged_s,deposited_kg_s,deposited_s,limited_cells"
    }

    /// The row of the last step.
    pub fn csv_row(&self) -> Option<String> {
        self.rows.last().map(|r| {
            format!(
                "{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{},{},{:.9e},{},{:.9e},{:.9e},{:.9e},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{}",
                r.time,
                r.condensed_kg_s,
                r.latent_w,
                r.nucleated_s,
                r.liquid_kg,
                r.number,
                r.max_saturation,
                r.capped_cells,
                r.sub_steps,
                r.handover_kg_s,
                r.handover_parcels,
                r.water_kg,
                r.activated_s,
                r.removed_s,
                r.pdf_cells,
                r.max_pdf_saturation,
                r.pdf_nucleation_s,
                r.mean_nucleation_s,
                r.merged_s,
                r.deposited_kg_s,
                r.deposited_s,
                r.limited_cells
            )
        })
    }
}

/// The vapour mass fraction of cell `c` (the closure species, last, is the
/// rest).
fn yv_of(y: &[Vec<f64>], iv: usize, n: usize, c: usize) -> f64 {
    if iv < n - 1 {
        y[iv][c].max(0.0)
    } else {
        (1.0 - (0..n - 1).map(|j| y[j][c].max(0.0)).sum::<f64>()).max(0.0)
    }
}

/// The handover of one cell (C3, D400): the quadrature nodes of the set
/// `mu` (`nm` moments, `nodes` nodes) above the radius `rh` leave the fog
/// whole, at most with the liquid `rho yl` the cell holds; `vol` is
/// 4/3 π ρ_l. Returns (droplets per m³, radius, liquid kg per m³) of each
/// node handed over and their number, and takes them out of `mu`.
///
/// A node of a nearly empty set can lie far outside the radii of the fog
/// (μ₀ of 10⁻⁵⁰ with a node at 10⁸ m): its radius is clamped as in
/// [`realisable`], and a node with less liquid than 10⁻¹² of the gas mass
/// makes no parcel (numerical dust, not droplets; it stays in the fog).
fn handover_nodes(
    mu: &mut [f64; 2 * nk::MAX_NODES],
    nm: usize,
    nodes: usize,
    rh: f64,
    vol: f64,
    rho: f64,
    yl: f64,
) -> ([(f64, f64, f64); nk::MAX_NODES], usize) {
    let q = nk::quadrature(&mu[..nm], nodes);
    let mut hand = [(0.0, 0.0, 0.0); nk::MAX_NODES];
    let mut nh = 0;
    let mut ml = 0.0;
    let dust = 1e-12 * rho;
    for i in 0..q.n {
        let r = q.r[i].clamp(NODE_RADIUS_MIN, NODE_RADIUS_MAX);
        if r > rh && q.w[i] > 0.0 && vol * q.w[i] * r * r * r >= dust {
            let m = vol * q.w[i] * r * r * r;
            hand[nh] = (q.w[i], r, m);
            ml += m;
            nh += 1;
        }
    }
    let have = rho * yl.max(0.0);
    let f = if ml > have && ml > 0.0 {
        have / ml
    } else {
        1.0
    };
    for h in hand.iter_mut().take(nh) {
        h.0 *= f;
        h.2 *= f;
        for k in 0..nm {
            mu[k] = (mu[k] - h.0 * nk_pow(h.1, k)).max(0.0);
        }
    }
    // (a node with no liquid left makes no parcel)
    let mut j = 0;
    for i in 0..nh {
        if hand[i].0 > 0.0 && hand[i].2 > 0.0 {
            hand[j] = hand[i];
            j += 1;
        }
    }
    (hand, j)
}

/// The sources of the moments (per m³ and s) of a cell over the points
/// `pts` of its β-PDF (C7, D488) with the quadrature `q` of its droplets,
/// into `ds`; returns (nucleation rate, dμ₃/dt). The PDF decides how many
/// droplets form, the cell mean how they grow: the nucleation rate is the
/// average over the PDF of those of its points (the closure of
/// presumed-PDF precipitation models), while growth and evaporation are
/// those of the cell mean `inp`. Growth averaged over the PDF with the
/// droplets the same at every ξ (the uncorrelated closure) lets a few
/// cold pockets of high S drive the condensation of the whole cell: a
/// closed cell at ξ = 0.35 condensed 27 g/kg in one step of 1 ms and
/// overheated by 56 K past its saturation, since the latent heat of the
/// pockets warmed every point, not the pockets. A cluster born in a
/// pocket grows out of its Kelvin barrier there within microseconds, far
/// below the time the pocket takes to mix, so the new droplets join the
/// cell's fog at 1.05 times the larger of their critical radius and the
/// radius a/ln S̄ that the saturation S̄ of the cell mean holds; a
/// sub-saturated cell keeps none (they would evaporate as their pockets
/// mix out).
/// The largest critical radius of the cell mean at which the droplets of
/// the PDF's pockets are kept (C7; m): 0.1 µm, which a cluster passes in
/// its pocket within well under a millisecond at the saturations that
/// nucleate. Near S̄ = 1 the radius a/ln S̄ that a newborn must outgrow
/// diverges, and so would the water of each new droplet: its sub-steps
/// shrank without end in the cold edge of a plume. A cell mean below
/// S̄ = exp(a/0.1 µm) ≈ 1.01 keeps no newborns, as the cell mean itself,
/// whose rate vanishes there.
const PDF_BIRTH_RADIUS_MAX: f64 = 1e-7;

/// The critical radius a/ln S̄ of the cell mean `inp` that the droplets of
/// the PDF's pockets must outgrow, `None` where it holds none of them
/// (sub-saturated, or the radius above [`PDF_BIRTH_RADIUS_MAX`]).
fn pdf_birth_radius(inp: &nk::FogInput) -> Option<f64> {
    let s = if inp.p_sat > 0.0 {
        inp.p_v / inp.p_sat
    } else {
        0.0
    };
    if !(s > 1.0) {
        return None;
    }
    let rk = nk::kelvin_length(inp) / ln(s);
    (rk <= PDF_BIRTH_RADIUS_MAX).then_some(rk)
}

/// The droplets born over the β-PDF of a cell (C7): their rate (1/(m³ s))
/// and the radius of their mean volume. The droplets grow and evaporate at
/// the cell mean `inp`.
fn pdf_births(inp: &nk::FogInput, pts: &[Pt]) -> (f64, f64) {
    // a newborn lives only if it outgrows the critical radius of the cell
    // mean, at which it grows once its pocket has mixed out: none in a
    // sub-saturated cell
    let Some(rk) = pdf_birth_radius(inp) else {
        return (0.0, 0.0);
    };
    let (mut n, mut v) = (0.0, 0.0);
    for p in pts {
        let nuc = nk::nucleation(&p.inp);
        if nuc.j > 0.0 {
            n += p.w * nuc.j;
            v += p.w * nuc.j * (nk::BIRTH_RADIUS * nuc.r_crit.max(rk)).powi(3);
        }
    }
    if n > 0.0 {
        (n, (v / n).cbrt())
    } else {
        (0.0, 0.0)
    }
}

/// Newborns count for the sub-step above this part of the droplets there.
const BURST: f64 = 0.01;
/// The part of the way to saturation a sub-step goes while they count.
const BURST_TAKE: f64 = 0.02;

/// The droplets born at a constant rate in a sub-step: `j` per m³ and
/// second at the radius `r[0]`, and the radius over their age as straight
/// pieces between (`t`, `r`), each up to 1.5 times the radius before.
#[derive(Clone, Copy, Default)]
struct Newborns {
    j: f64,
    n: usize,
    t: [f64; Self::PIECES],
    r: [f64; Self::PIECES],
    g: [f64; Self::PIECES],
}

impl Newborns {
    const PIECES: usize = 16;

    fn of(inp: &nk::FogInput, j: f64, rb: f64) -> Self {
        let mut b = Self {
            j,
            n: 1,
            ..Default::default()
        };
        b.r[0] = rb;
        b.g[0] = nk::growth(inp, 1.25 * rb).max(0.0);
        while b.n < Self::PIECES && b.g[b.n - 1] > 0.0 {
            let (i, r) = (b.n, b.r[b.n - 1]);
            b.t[i] = b.t[i - 1] + 0.5 * r / b.g[i - 1];
            b.r[i] = 1.5 * r;
            b.g[i] = nk::growth(inp, 1.25 * b.r[i]).max(0.0);
            b.n += 1;
        }
        b
    }

    /// The moments (per m³) of the droplets born over `h` seconds, at its
    /// end: j ∫₀ʰ r(age)^k d age.
    fn after(&self, h: f64) -> [f64; 2 * nk::MAX_NODES] {
        let mut m = [0.0; 2 * nk::MAX_NODES];
        for i in 0..self.n {
            let end = if i + 1 < self.n {
                self.t[i + 1].min(h)
            } else {
                h
            };
            let dt = end - self.t[i];
            if !(dt > 0.0) {
                break;
            }
            let (a, b) = (self.r[i], self.r[i] + self.g[i] * dt);
            // the mean of r^k over a straight piece: Σ a^i b^(k−i)/(k+1)
            let mut sum = 1.0;
            let mut bk = 1.0;
            for (k, m) in m.iter_mut().enumerate() {
                *m += self.j * dt * sum / (k + 1) as f64;
                bk *= b;
                sum = sum * a + bk;
            }
        }
        m
    }
}

/// The longest sub-step (s) at the growth rates `g` (m/s) of the nodes of
/// `q`: nodes that take a tenth or more of the condensing vapour at most
/// double their radius, the others grow by at most the larger of their
/// radius and the mean free path `lambda` of the gas, below which G hardly
/// depends on the radius.
fn longest(q: &nk::Quadrature, g: &[f64; nk::MAX_NODES], lambda: f64) -> f64 {
    let area = |i: usize| q.w[i] * q.r[i] * q.r[i] * g[i].max(0.0);
    let all: f64 = (0..q.n).map(area).sum();
    (0..q.n)
        .filter(|&i| g[i] > 0.0 && q.w[i] > 0.0)
        .map(|i| {
            if area(i) >= 0.1 * all {
                q.r[i] / g[i]
            } else {
                q.r[i].max(lambda) / g[i]
            }
        })
        .fold(f64::INFINITY, f64::min)
}

/// The nodes of a quadrature after a sub-step.
struct Sizes {
    q: nk::Quadrature,
    /// The change of μ₃ (1), without the newborns.
    gain: f64,
    /// The droplets that evaporated (1/m³).
    lost: f64,
}

impl Sizes {
    /// Every node at r + x. One that shrinks past [`NODE_RADIUS_MIN`] is
    /// gone with its droplets, or stops at `floor` times its radius
    /// (`floor` > 0: droplets on nuclei, whose haze has a radius of its own).
    fn of(q: &nk::Quadrature, x: &[f64; nk::MAX_NODES], floor: f64) -> Self {
        let mut m = Self {
            q: nk::Quadrature::default(),
            gain: 0.0,
            lost: 0.0,
        };
        for i in 0..q.n {
            let (w, r) = (q.w[i], q.r[i]);
            let x = x[i].max((floor - 1.0) * r);
            let to = r + x;
            if to < NODE_RADIUS_MIN && floor == 0.0 {
                m.lost += w;
                m.gain -= w * r * r * r;
                continue;
            }
            m.q.r[m.q.n] = to;
            m.q.w[m.q.n] = w;
            m.q.n += 1;
            // (r + x)³ − r³ without the cancellation
            m.gain += w * x * (3.0 * r * (r + x) + x * x);
        }
        m
    }
}

/// The implicit rate S_p (1/s, ≤ 0) that takes the part `f` (−1 ≤ f < 0)
/// of a scalar in a step of size `dt` with the leading BDF coefficient
/// `a0`, without transport: (a₀/Δt − S_p) φ_new = (a₀/Δt) φ_old gives
/// φ_new = (1 + f) φ_old for S_p = a₀ f/((1 + f) Δt) (C6: the free nuclei,
/// whose activation takes nearly all of them at once; the rate f/Δt would
/// leave half, to be activated again in the next step). A part near 1 is
/// capped at 1 − 10⁻⁹.
fn implicit_sink(f: f64, a0: f64, dt: f64) -> f64 {
    let f = f.clamp(-1.0 + 1e-9, 0.0);
    a0 * f / ((1.0 + f) * dt)
}

/// x^(1/3) with the in-house exp and ln (D93 (6)); 0 for x ≤ 0.
pub(crate) fn cbrt(x: f64) -> f64 {
    use foehncraft_core::Real as _;
    if x > 0.0 {
        (x.ln_of() / 3.0).exp_of()
    } else {
        0.0
    }
}

/// ln x with the in-house ln (D93 (6)).
fn ln(x: f64) -> f64 {
    use foehncraft_core::Real as _;
    x.ln_of()
}

fn nk_pow(x: f64, k: usize) -> f64 {
    let mut p = 1.0;
    for _ in 0..k {
        p *= x;
    }
    p
}

fn exact(v: &[f64]) -> f64 {
    use foehncraft_core::exact::ExactSumIter as _;
    v.iter().exact_sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(m: &[f64]) -> [f64; 2 * nk::MAX_NODES] {
        let mut a = [0.0; 2 * nk::MAX_NODES];
        a[..m.len()].copy_from_slice(m);
        a
    }

    /// The optics of a monodisperse fog (C9): one node of 5 µm droplets,
    /// 10⁸ per m³; green light sees about twice the cross section, the
    /// Sauter diameter is the droplet diameter, the geometric limit absorbs
    /// the cross section and does not scatter.
    #[test]
    fn optics_of_a_monodisperse_fog() {
        let f = FogSection {
            nodes: 1,
            ..FogSection::default()
        };
        let (n, r) = (1e8, 5e-6);
        let mu = [n, n * r, 0.0, 0.0, 0.0, 0.0];
        let o = FogOpticsSetup::of(&f).unwrap();
        let c = o.cell(&mu, 290.0, None);
        let area = std::f64::consts::PI * r * r * n;
        assert!((c.number - n).abs() < 1e-6 * n);
        assert!((c.d32 - 2.0 * r).abs() < 1e-9 * r, "{}", c.d32);
        // Q_ext of green light at x = 57 is 2.0 to 2.2
        let q = c.cloud.visible / area;
        assert!(q > 1.95 && q < 2.25, "{q}");
        assert!((o.visibility(&c) - 3.912 / c.cloud.visible).abs() < 1e-9);
        // 5 µm water droplets in the thermal infrared: Planck-mean Q_abs
        // near 0.6 to 1, scattering with g of 0.6 to 0.9
        let qa = c.cloud.absorption / area;
        let qs = c.cloud.scattering / area;
        assert!(qa > 0.5 && qa < 1.05, "Q_abs {qa}");
        assert!(qs > 0.2 && qs < 1.5, "Q_sca {qs}");
        assert!(c.cloud.asymmetry > 0.5 && c.cloud.asymmetry < 0.95);
        let g = FogSection {
            nodes: 1,
            optics: Some(FogOptics {
                model: OpticsModel::Geometric,
                ..FogOptics::default()
            }),
            ..FogSection::default()
        };
        let cg = FogOpticsSetup::of(&g).unwrap().cell(&mu, 290.0, None);
        assert!((cg.cloud.absorption / area - 1.0).abs() < 1e-12);
        assert_eq!(cg.cloud.scattering, 0.0);
        assert!((cg.cloud.visible / area - 2.0).abs() < 1e-12);
        // the liquid sets the number at the sizes of the moments
        let lwc = 4.0 / 3.0 * std::f64::consts::PI * r.powi(3) * n * 998.0;
        let c2 = o.cell(&mu, 290.0, Some(2.0 * lwc));
        assert!((c2.number / (2.0 * n) - 1.0).abs() < 1e-9);
        assert!((c2.d32 - 2.0 * r).abs() < 1e-9 * r);
        assert!((c2.cloud.visible / c.cloud.visible - 2.0).abs() < 1e-9);
        assert_eq!(o.cell(&mu, 290.0, Some(0.0)), CellOptics::default());
        // no droplets, no optics
        let none = o.cell(&[0.0; 6], 290.0, None);
        assert_eq!(none, CellOptics::default());
        assert_eq!(o.visibility(&none), 1e5);
    }

    #[test]
    fn an_implicit_sink_takes_exactly_its_part() {
        // without transport: (a0/dt − S_p) φ_new = (a0/dt) φ_old
        for (f, a0) in [(-0.3, 1.0), (-0.999, 1.0), (-0.5, 1.5), (-1.0, 1.0)] {
            let dt = 1e-3;
            let sp = implicit_sink(f, a0, dt);
            let ratio = (a0 / dt) / (a0 / dt - sp);
            assert!((ratio - (1.0 + f)).abs() < 1e-8, "{f} {a0}: {ratio}");
        }
    }

    #[test]
    fn falling_droplets_free_their_nuclei_and_never_outnumber_them() {
        let mut n = Nuclei::default();
        n.total[0] = 1e9;
        n.free[0] = 2e8; // 8e8 activated
        n.total[1] = 1e8;
        n.free[1] = 0.0; // 1e8 activated
        n.core = 9e8 * 1e-22;
        n.solute = 0.5 * n.core;
        // a third of the 9e8 droplets fall back
        n.take(3e8, 9e8, 2, true);
        assert!((n.active(0) + n.active(1) - 6e8).abs() < 1.0);
        assert!(
            (n.active(0) / n.active(1) - 8.0).abs() < 1e-9,
            "in proportion"
        );
        assert!((n.core / (6e8 * 1e-22) - 1.0).abs() < 1e-12);
        // a handover takes the nuclei away with the droplets
        let before = n.total[0] + n.total[1];
        n.take(6e7, 6e8, 2, false);
        assert!((before - n.total[0] - n.total[1] - 6e7).abs() < 1.0);
        // more activated nuclei than droplets: the rest are free again
        n.tie(1e8, 2);
        assert!((n.active(0) + n.active(1) - 1e8).abs() < 1.0);
        n.tie(0.0, 2);
        assert_eq!(
            (n.active(0), n.active(1), n.core, n.solute),
            (0.0, 0.0, 0.0, 0.0)
        );
    }

    #[test]
    fn newborns_grow_from_the_moment_of_their_birth() {
        // a straight path: r = 1 nm + 2 mm/s · age
        let mut b = Newborns {
            j: 1e20,
            n: 1,
            ..Default::default()
        };
        (b.r[0], b.g[0]) = (1e-9, 2e-3);
        let h = 1e-5;
        let m = b.after(h);
        assert!((m[0] / 1e15 - 1.0).abs() < 1e-12);
        for k in 1..6 {
            let (a, e) = (1e-9_f64, 2.1e-8_f64);
            let exact = 1e20 * (e.powi(k + 1) - a.powi(k + 1)) / (f64::from(k + 1) * 2e-3);
            assert!((m[k as usize] / exact - 1.0).abs() < 1e-12, "k {k}");
        }
        // cut in two pieces it is the same
        let mut c = b;
        c.n = 2;
        (c.t[1], c.r[1], c.g[1]) = (4e-6, 9e-9, 2e-3);
        for (x, y) in c.after(h).iter().zip(m) {
            assert!((x / y - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn droplets_move_along_the_radius_and_vanish() {
        let q = nk::Quadrature {
            n: 2,
            w: [2e12, 1e11, 0.0],
            r: [1e-9, 5e-8, 0.0],
            reduced: false,
        };
        // the small ones evaporate, the large ones grow by 3 nm
        let x = [-4e-9, 3e-9, 0.0];
        let m = Sizes::of(&q, &x, 0.0);
        assert_eq!((m.q.n, m.q.w[0], m.lost), (1, 1e11, 2e12));
        assert!((m.q.r[0] / 5.3e-8 - 1.0).abs() < 1e-12);
        let exact = 1e11 * (5.3e-8_f64.powi(3) - 5e-8_f64.powi(3)) - 2e12 * 1e-27;
        assert!(
            (m.gain / exact - 1.0).abs() < 1e-9,
            "{:e} {exact:e}",
            m.gain
        );
        // on nuclei they stop at half their radius per sub-step
        let m = Sizes::of(&q, &x, 0.5);
        assert_eq!((m.q.n, m.q.r[0], m.lost), (2, 0.5e-9, 0.0));
        // the sub-step: the nodes that take the vapour at most double, a
        // newborn beside them grows by a mean free path at most
        let g = [4e-3, 3e-3, 0.0];
        assert!((longest(&q, &g, 7e-8) / (5e-8 / 3e-3) - 1.0).abs() < 1e-12);
        assert!((longest(&q, &g, 0.0) / (1e-9 / 4e-3) - 1.0).abs() < 1e-12);
        assert_eq!(longest(&q, &[-1.0, -1.0, 0.0], 7e-8), f64::INFINITY);
    }

    #[test]
    fn the_moments_follow_the_liquid_with_their_number_and_shape() {
        // a log-normal of 8 µm and spread 1.6 beside a liquid the transport
        // left 40 % larger or smaller: number and relative widths stay
        let (n, r, v) = (1e9, 8e-6_f64, 1.6_f64.ln().powi(2));
        let mut m = [0.0; 6];
        for (k, m) in m.iter_mut().enumerate().take(4) {
            let k = k as f64;
            *m = n * r.powf(k) * (0.5 * k * k * v).exp();
        }
        for f in [0.6, 1.0, 1.4] {
            let t = tie_moments(m, 4, 2, f * m[3]);
            assert_eq!(t[0], m[0]);
            assert_eq!(t[3], f * m[3]);
            let width = |m: &[f64; 6]| [m[0] * m[2] / (m[1] * m[1]), m[1] * m[3] / (m[2] * m[2])];
            for (a, b) in width(&t).iter().zip(width(&m)) {
                assert!((a / b - 1.0).abs() < 1e-12, "{f}: {a} {b}");
            }
            assert_eq!(realisable(t, 4, 2), t, "still two nodes");
        }
        // droplets of one size stay so, with the volume of the liquid (they
        // kept their own radius before, and lost the liquid each step)
        let one = [1e9, 1e4, 0.1, 1e-6, 0.0, 0.0];
        let t = realisable(tie_moments(one, 4, 2, 2e-6), 4, 2);
        assert!((t[3] / 2e-6 - 1.0).abs() < 1e-12 && t[0] == 1e9);
        assert!((t[1] / (1e9 * 2e-15_f64.cbrt()) - 1.0).abs() < 1e-12);
        // no radii, no droplets, no liquid
        assert!(
            (tie_moments([1e9, 0.0, 0.0, 0.0, 0.0, 0.0], 4, 2, 1e-6)[1] / 1e4 - 1.0).abs() < 1e-12
        );
        assert_eq!(
            realisable(tie_moments([0.0; 6], 4, 2, 1e-6), 4, 2),
            [0.0; 6]
        );
        assert_eq!(realisable(tie_moments(m, 4, 2, 0.0), 4, 2), [0.0; 6]);
    }

    #[test]
    fn a_realisable_set_is_kept_bit_for_bit() {
        // two nodes: 1e12 droplets/m³ at 0.1 µm and 1e11 at 1 µm
        let (w, r): ([f64; 2], [f64; 2]) = ([1e12, 1e11], [1e-7, 1e-6]);
        let m: Vec<f64> = (0..4)
            .map(|k| w[0] * r[0].powi(k) + w[1] * r[1].powi(k))
            .collect();
        assert_eq!(realisable(set(&m), 4, 2), set(&m));
    }

    #[test]
    fn moments_limited_apart_give_a_bounded_set() {
        // μ₀ near zero with μ₁ not (as the transport leaves a cell at the
        // edge of a fog): one node at μ₁/μ₀ = 1 m, whose μ₂ = μ₁²/μ₀ was
        // without bound; the node is clamped to the largest fog radius
        let m = set(&[1e-6, 1e-6, -5.0, 1e-20]);
        let out = realisable(m, 4, 2);
        assert!(out[2] > 0.0 && out[2] <= 1e-6 * NODE_RADIUS_MAX * NODE_RADIUS_MAX * 1.000_001);
        // no droplets or no liquid: no fog
        assert_eq!(realisable(set(&[-1.0, 1e-6, 1e-12, 1e-18]), 4, 2), [0.0; 6]);
        assert_eq!(realisable(set(&[1e9, 1e3, 1e-3, -1e-9]), 4, 2), [0.0; 6]);
    }

    /// One node of `w` droplets per m³ at radius `r`: its four moments.
    fn mono(w: f64, r: f64) -> [f64; 2 * nk::MAX_NODES] {
        set(&[w, w * r, w * r * r, w * r * r * r])
    }

    #[test]
    fn a_nearly_empty_cell_hands_over_no_giant_parcel() {
        // the crash of the pulsed humid jet: a cell at the edge of the fog
        // with μ₀ = 10⁻⁵⁰ and its node at 10⁸ m became a parcel 10⁸ m
        // across, and the flow solve broke within a few steps
        let vol = 4.0 / 3.0 * core::f64::consts::PI * 998.0;
        let (rho, rh) = (1.2, 5e-6);
        let mut mu = mono(1e-50, 1e8);
        let before = mu;
        let (_, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3);
        assert_eq!(n, 0, "numerical dust makes no parcel");
        assert_eq!(mu, before, "the dust stays in the fog");
        // a node beyond the largest fog radius with real liquid in it is
        // handed over at that radius, never beyond
        let mut mu = mono(1e3, 1e-3);
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1.0);
        assert_eq!(n, 1);
        assert!(hand[0].1 <= NODE_RADIUS_MAX, "{:e}", hand[0].1);
        assert!(
            hand.iter()
                .all(|h| h.0.is_finite() && h.1.is_finite() && h.2.is_finite())
        );
    }

    #[test]
    fn a_fog_node_above_the_radius_is_handed_over_whole() {
        let vol = 4.0 / 3.0 * core::f64::consts::PI * 998.0;
        let (rho, rh) = (1.2, 5e-6);
        // 10⁸ droplets per m³ at 10 µm: 4.2e-4 kg/m³ of liquid, the cell
        // holds 1.2e-3 kg/m³
        let (w, r) = (1e8, 10e-6);
        let mut mu = mono(w, r);
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3);
        assert_eq!(n, 1);
        assert!((hand[0].0 / w - 1.0).abs() < 1e-9);
        assert!((hand[0].1 / r - 1.0).abs() < 1e-9);
        assert!((hand[0].2 / (vol * w * r * r * r) - 1.0).abs() < 1e-9);
        assert!(mu[0] < 1e-6 * w && mu[3] < 1e-6 * w * r * r * r, "{mu:?}");
        // at most the liquid the cell holds: a tenth of the node's liquid
        let mut mu = mono(w, r);
        let have = 0.1 * vol * w * r * r * r;
        let (hand, n) = handover_nodes(&mut mu, 4, 2, rh, vol, rho, have / rho);
        assert_eq!(n, 1);
        assert!((hand[0].2 / have - 1.0).abs() < 1e-9);
        // a node below the radius stays
        let mut mu = mono(w, 1e-6);
        assert_eq!(handover_nodes(&mut mu, 4, 2, rh, vol, rho, 1e-3).1, 0);
    }

    /// A turbulent duct (C7): moist air at 90 °C (Y_H2O = 0.40) through the
    /// lower half of the inlet, dry air at −5 °C through the upper half.
    pub(crate) const DUCT: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.2, 0.04, 0.01]
cells = [24, 8, 1]
split = [ { boundary = "xmin", axis = "y", at = 0.02, name = "cold" } ]

[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas" }
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.8e-5

[fluid]
material = "gas"
temperature = 268.15
operating_pressure = 101325.0
pressure_values = "gauge"

[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"

[initial]
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0

[energy]
initial = 268.15
density = "variable"

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = { mass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 } }
diffusion = "schmidt"
schmidt = 0.7
properties = "mixture"

[fog]
max_sub_steps = 2000

[fog.turbulence]
model = "beta-pdf"
stream = ["xmin"]

[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0
[boundary.xmin.energy]
temperature = 363.15
[boundary.xmin.species]
mass_fractions = { H2O = 0.40, O2 = 0.1399, N2 = 0.4601 }

[boundary.cold]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0
[boundary.cold.energy]
temperature = 268.15
[boundary.cold.species]
mass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 }

[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0

[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
heat_flux = 0.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
heat_flux = 0.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[time]
scheme = "bdf1"
time_step = 1e-3
end_time = 0.03

[solver]
tolerance = 1e-6
max_iterations = 200
outer_iterations = 4

[solver.scalar]
limiter = "mlp"

[verification]
require_convergence = false
"#;

    fn duct_fog() -> (Fog, Streams) {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        let case = crate::case::FlowCase::from_toml(DUCT, dir).unwrap();
        let st = streams(&case).unwrap();
        (Fog::of(&case, &[1.0]).unwrap().unwrap(), st)
    }

    /// The adiabatic mixture of the two streams at ξ, without fog: the
    /// mass fractions and the temperature of the mixed enthalpy.
    fn frozen(fog: &Fog, st: &Streams, xi: f64) -> (Vec<f64>, f64) {
        let n = fog.species.len();
        let hm = |y: &[f64], t: f64| (0..n).map(|i| y[i] * fog.h(i, t)).sum::<f64>();
        let y: Vec<f64> = (0..n)
            .map(|i| (1.0 - xi) * st.y[0][i] + xi * st.y[1][i])
            .collect();
        let h = (1.0 - xi) * hm(&st.y[0], st.t[0]) + xi * hm(&st.y[1], st.t[1]);
        let mut t = (1.0 - xi) * st.t[0] + xi * st.t[1];
        for _ in 0..30 {
            let cp: f64 = (0..n).map(|i| y[i] * fog.species[i].cp(t)).sum();
            t -= (hm(&y, t) - h) / cp;
        }
        (y, t)
    }

    /// The saturation ratio of mass fractions `y` at `t`.
    fn saturation(fog: &Fog, y: &[f64], t: f64) -> f64 {
        let moles: f64 = (0..y.len())
            .filter(|&i| !fog.species[i].is_condensed())
            .map(|i| y[i] / fog.species[i].molar_mass)
            .sum();
        let xv = y[fog.iv] / fog.species[fog.iv].molar_mass / moles;
        fog.p0 * xv / fog.liquid.saturation_pressure(t)
    }

    #[test]
    fn the_points_of_the_pdf_lie_on_the_mixing_line() {
        let (fog, st) = duct_fog();
        let ps = fog.pdf.as_ref().unwrap();
        for (xi, seg) in [(0.3, 0.2), (0.12, 0.05), (0.7, 0.6)] {
            let (y, t) = frozen(&fog, &st, xi);
            let pc = fog.pdf_cell(ps, &y, t, xi, seg).unwrap();
            let q = bp::quadrature(xi, seg, ps.points);
            assert_eq!(pc.n, q.n);
            let (mut w, mut yv) = (0.0, 0.0);
            for j in 0..pc.n {
                // a cell on the frozen mixing line: its points are the
                // adiabatic mixtures of the streams at their ξ
                let (yj, tj) = frozen(&fog, &st, q.x[j]);
                assert!(
                    (pc.t[j] - tj).abs() < 1e-6,
                    "ξ {}: T {} vs {tj}",
                    q.x[j],
                    pc.t[j]
                );
                assert!((pc.yv[j] - yj[fog.iv]).abs() < 1e-12);
                w += pc.w[j];
                yv += pc.w[j] * pc.yv[j];
            }
            assert!((w - 1.0).abs() < 1e-12);
            assert!(
                (yv - y[fog.iv]).abs() < 1e-12,
                "mean vapour {yv} vs {}",
                y[fog.iv]
            );
        }
        // no variance: no PDF (the cell mean)
        let (y, t) = frozen(&fog, &st, 0.3);
        assert!(fog.pdf_cell(ps, &y, t, 0.3, 0.0).is_none());
    }

    #[test]
    fn the_pdf_nucleates_on_the_flank_and_less_at_the_peak() {
        let (fog, st) = duct_fog();
        let ps = fog.pdf.as_ref().unwrap();
        // the peak of the saturation on the mixing line (about 8 at a
        // seventh of the jet's gas)
        let (mut xp, mut sp) = (0.0, 0.0);
        for i in 1..400 {
            let xi = i as f64 / 400.0;
            let (y, t) = frozen(&fog, &st, xi);
            let s = saturation(&fog, &y, t);
            if s > sp {
                (xp, sp) = (xi, s);
            }
        }
        assert!(
            sp > 6.0 && sp < 10.0 && xp > 0.08 && xp < 0.25,
            "peak S {sp} at {xp}"
        );
        let step = |xi: f64, seg: f64| {
            let (y, t) = frozen(&fog, &st, xi);
            let mw: f64 = (0..y.len())
                .filter(|&i| !fog.species[i].is_condensed())
                .map(|i| y[i] / fog.species[i].molar_mass)
                .sum();
            let rho = fog.p0 / (ks::R * t * mw);
            let pc = fog.pdf_cell(ps, &y, t, xi, seg).unwrap();
            fog.cell_step(
                &y,
                t,
                fog.p0,
                rho,
                [0.0; 2 * nk::MAX_NODES],
                Nuclei::default(),
                1e-7,
                Some(&pc),
            )
        };
        // on the warm flank the cell mean nucleates (next to) nothing, its
        // cold pockets near the peak a great deal
        let o = step(0.5, 0.3);
        assert!(
            o.pdf && o.j_pdf > 1e3 * o.j_mean.max(1.0),
            "flank: {} vs {}",
            o.j_pdf,
            o.j_mean
        );
        assert!(o.s_pdf > 0.0 && o.nucleated > 0.0);
        // at the peak of the rate on the mixing line (a little warmer than
        // that of S: the rate rises with T at the same S) the PDF spreads
        // the cell over lower rates
        let (mut xj, mut jp) = (0.0, 0.0);
        for i in 1..200 {
            let xi = i as f64 / 400.0;
            let o = step(xi, 0.05);
            if o.j_mean > jp {
                (xj, jp) = (xi, o.j_mean);
            }
        }
        let o = step(xj, 0.05);
        assert!(xj >= xp - 0.01, "the rate peaks at {xj}, S at {xp}");
        assert!(o.j_pdf < o.j_mean, "peak: {} vs {}", o.j_pdf, o.j_mean);
    }

    /// A closed cell without fog at (`y`, `t`) after `end` seconds, every
    /// droplet followed along its radius: each short step adds a cohort of
    /// newborns, all cohorts grow by the kernels' G(r) (midpoint rule), the
    /// vapour and the temperature follow the liquid. Returns the number per
    /// m³, the mean radii μ₁/μ₀ and (μ₃/μ₀)^(1/3), the liquid (kg/m³) and T.
    fn cohorts(fog: &Fog, y: &[f64], t0: f64, rho: f64, end: f64) -> [f64; 5] {
        let vol = 4.0 / 3.0 * core::f64::consts::PI * fog.rho_l;
        let mut yy = [0.0; ks::MAX_SPECIES];
        yy[..y.len()].copy_from_slice(y);
        let mix = ks::mixture(&fog.species, &yy[..y.len()], t0);
        let mv = fog.species[fog.iv].molar_mass;
        let rest: f64 = (0..y.len())
            .filter(|&i| i != fog.iv && !fog.species[i].is_condensed())
            .map(|i| y[i] / fog.species[i].molar_mass)
            .sum();
        let air = (0..y.len())
            .filter(|&i| i != fog.iv && !fog.species[i].is_condensed())
            .max_by(|&a, &b| {
                let m = |i: usize| y[i] / fog.species[i].molar_mass;
                m(a).total_cmp(&m(b))
            })
            .unwrap();
        let diff = ks::binary_diffusion(&fog.species[fog.iv], &fog.species[air], t0, fog.p0);
        let lambda = mix.viscosity / fog.p0
            * (core::f64::consts::PI * ks::R * t0 / (2.0 * mix.molar_mass)).sqrt();
        let latent = |t: f64| fog.h(fog.iv, t) - fog.h(fog.il, t);
        let input = |yv: f64, t: f64| nk::FogInput {
            liquid: fog.liquid,
            t,
            p_v: fog.p0 * (yv / mv) / (yv / mv + rest),
            p_sat: fog.liquid.saturation_pressure(t),
            sigma: fog.liquid.surface_tension(t),
            rho_l: fog.rho_l,
            m_v: mv,
            latent: latent(t),
            k_g: mix.conductivity,
            diff,
            lambda,
            model: nk::model::SELF_CONSISTENT,
            factor: fog.cfg.factor,
            core: 0.0,
            solute: 0.0,
            p: fog.p0,
            law: nk::law::MASON,
            gamma: 0.0,
        };
        let (mut yv, mut t, mut time) = (y[fog.iv], t0, 0.0);
        let mut w: Vec<[f64; 2]> = Vec::new();
        while time < end {
            let i = input(yv, t);
            let nuc = nk::nucleation(&i);
            let rate: f64 = w
                .iter()
                .map(|c| 3.0 * c[0] * c[1] * c[1] * nk::growth(&i, c[1]))
                .sum();
            let gap = rho * yv * (1.0 - i.p_sat / i.p_v).abs().max(1e-4);
            let mut h = (end - time).min(0.01 * gap / (vol * rate).abs().max(1e-300));
            for c in &w {
                h = h.min(0.2 * c[1].max(0.1 * lambda) / nk::growth(&i, c[1]).abs().max(1e-300));
            }
            let n: f64 = w.iter().map(|c| c[0]).sum();
            if nuc.j > 1e-6 * n / end {
                h = h.min((0.02 * n / nuc.j).max(1e-9));
            }
            let before: f64 = w.iter().map(|c| c[0] * c[1].powi(3)).sum();
            for c in &mut w {
                let mid = (c[1] + 0.5 * h * nk::growth(&i, c[1])).max(1e-10);
                c[1] = (c[1] + h * nk::growth(&i, mid)).max(0.0);
            }
            w.retain(|c| c[1] > 1e-10);
            if nuc.j > 1e-6 * n / end {
                w.push([nuc.j * h, nk::BIRTH_RADIUS * nuc.r_crit]);
            }
            let after: f64 = w.iter().map(|c| c[0] * c[1].powi(3)).sum();
            let dm = vol * (after - before) / rho;
            yv -= dm;
            t += dm * latent(t) / mix.cp;
            time += h;
        }
        let m = |k: i32| w.iter().map(|c| c[0] * c[1].powi(k)).sum::<f64>();
        [m(0), m(1) / m(0), (m(3) / m(0)).cbrt(), vol * m(3), t]
    }

    #[test]
    fn a_burst_of_nucleation_meets_the_droplets_followed_one_by_one() {
        let (fog, st) = duct_fog();
        // the mixture of the quench duct at three places: a strong burst
        // of small droplets, a stronger one, a weak one of large droplets
        for xi in [0.1, 0.2, 0.35] {
            let (y0, t0) = frozen(&fog, &st, xi);
            let n: f64 = (0..y0.len())
                .filter(|&i| !fog.species[i].is_condensed())
                .map(|i| y0[i] / fog.species[i].molar_mass)
                .sum();
            let rho = fog.p0 / (ks::R * t0 * n);
            let r = cohorts(&fog, &y0, t0, rho, 1e-3);
            // one millisecond in 1, 5 and 50 steps of the flow
            for steps in [1, 5, 50] {
                let (mut y, mut t, mut mu) = (y0.clone(), t0, [0.0; 2 * nk::MAX_NODES]);
                for _ in 0..steps {
                    let dt = 1e-3 / f64::from(steps);
                    let o = fog.cell_step(&y, t, fog.p0, rho, mu, Nuclei::default(), dt, None);
                    assert!(!o.capped && o.steps < 60, "{} sub-steps", o.steps);
                    y[fog.iv] += o.dyv;
                    y[fog.il] -= o.dyv;
                    t = o.t_end;
                    for k in 0..4 {
                        mu[k] += o.dmu[k];
                    }
                }
                let c = [
                    mu[0],
                    mu[1] / mu[0],
                    (mu[3] / mu[0]).cbrt(),
                    rho * y[fog.il],
                    t,
                ];
                eprintln!("xi {xi}, {steps} steps: {c:?} against {r:?}");
                let ratio = c[0] / r[0];
                assert!(ratio > 0.7 && ratio < 1.5, "number {ratio}");
                assert!((c[1] / r[1] - 1.0).abs() < 0.15, "radius {}", c[1] / r[1]);
                assert!((c[3] / r[3] - 1.0).abs() < 0.02, "liquid {}", c[3] / r[3]);
                assert!((c[4] - r[4]).abs() < 0.1, "T {}", c[4] - r[4]);
            }
        }
    }

    #[test]
    fn a_closed_cell_on_the_pdf_settles_at_saturation_with_more_droplets() {
        // a closed cell at a third of jet fluid, half segregated, run for
        // a few steps of 1 ms with the cell mean and over the PDF: both
        // settle near saturation at the same temperature (growth at the
        // cell mean), the PDF's pockets near the peak of the mixing line
        // nucleate far more droplets; growth averaged over the PDF had
        // condensed 27 g/kg in the first step and overheated it by 56 K
        let (fog, st) = duct_fog();
        let ps = fog.pdf.as_ref().unwrap();
        let (xi, seg) = (0.35, 0.28);
        let run = |use_pdf: bool| {
            let (mut y, mut t) = frozen(&fog, &st, xi);
            let mut mu = [0.0; 2 * nk::MAX_NODES];
            let mut tmax = t;
            for _ in 0..5 {
                let mw: f64 = (0..y.len())
                    .filter(|&i| !fog.species[i].is_condensed())
                    .map(|i| y[i] / fog.species[i].molar_mass)
                    .sum();
                let rho = fog.p0 / (ks::R * t * mw);
                let pc = if use_pdf {
                    fog.pdf_cell(ps, &y, t, xi, seg)
                } else {
                    None
                };
                let o = fog.cell_step(&y, t, fog.p0, rho, mu, Nuclei::default(), 1e-3, pc.as_ref());
                assert_eq!(o.pdf, use_pdf);
                y[fog.iv] += o.dyv;
                y[fog.il] -= o.dyv;
                t = o.t_end;
                tmax = tmax.max(t);
                for k in 0..4 {
                    mu[k] = (mu[k] + o.dmu[k]).max(0.0);
                }
            }
            (t, tmax, saturation(&fog, &y, t), mu[0], y[fog.il])
        };
        let (tm, tmaxm, sm, nm_, _) = run(false);
        let (tp, tmaxp, sp, np_, ylp) = run(true);
        assert!((0.9..1.1).contains(&sm), "cell mean: S {sm}");
        assert!((0.9..1.1).contains(&sp), "PDF: S {sp}");
        assert!((tp - tm).abs() < 3.0, "T {tp} vs {tm}");
        assert!(tmaxp < tmaxm + 3.0, "the PDF overheats: {tmaxp} vs {tmaxm}");
        assert!(
            ylp > 0.0 && np_ > 100.0 * nm_,
            "droplets {np_:e} vs {nm_:e}"
        );
    }
}
