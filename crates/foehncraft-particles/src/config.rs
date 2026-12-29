//! The `[spray]` table of the case file (L12, D240 to D246).

use anyhow::{Result, bail};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use foehncraft_kernels::breakup::{Cavitation, NozzleTurbulence};

/// What a parcel does when it reaches a boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum BoundaryMode {
    /// The parcel stays on the wall: it leaves the flow and its mass is
    /// booked as deposited on that boundary (the wall film of D123 takes
    /// over from here later).
    #[default]
    Stick,
    /// The parcel bounces back with the restitution coefficients of the
    /// boundary.
    Rebound,
    /// The parcel leaves the domain (inlets, outlets, open boundaries).
    Escape,
    /// Mirror reflection (symmetry planes and slip walls): the normal
    /// velocity changes sign, nothing is lost; the normal fluctuation of
    /// the parcel's eddy changes sign with it (the parcel goes on in the
    /// mirror image of the flow, D308).
    Mirror,
}

/// A boundary's behaviour for parcels, `[spray.boundary.<name>]`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct SprayBoundary {
    /// What a parcel does there; by default `wall_mode` on walls, `mirror`
    /// on symmetry planes and slip walls, `escape` on every other boundary.
    pub mode: Option<BoundaryMode>,
    /// Restitution of the normal velocity in `rebound` (0 to 1, default 1).
    pub restitution_normal: Option<f64>,
    /// Restitution of the tangential velocity in `rebound` (0 to 1,
    /// default 1: no friction).
    pub restitution_tangential: Option<f64>,
}

/// The liquid of the parcels: a constant density and specific heat, and
/// for the evaporation (SP4, SP5) the species it evaporates into, its
/// vapour pressure law and its latent heat at one temperature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Liquid {
    /// Name, for the log and the output.
    pub name: String,
    /// Density (kg/m³).
    pub density: f64,
    /// Specific heat (J/(kg K)), constant (SP2b: sensible heat).
    pub specific_heat: f64,
    /// Temperature of the injected liquid (K), unless an injector gives
    /// its own.
    pub temperature: f64,
    /// The species of `[species]` the liquid evaporates into (SP4), for
    /// example `"H2O"`; needed with `[spray.evaporation]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour: Option<String>,
    /// The vapour pressure law: `water` (the auxiliary equation of the
    /// IAPWS-95 formulation, Wagner and Pruss 1993) or `library` (the
    /// Wagner-form fit of the `library` liquid, which sets it).
    pub saturation: Saturation,
    /// Latent heat of vaporisation (J/kg) at `latent_heat_temperature`
    /// (default 2.4417e6 J/kg, water at 298.15 K, IAPWS-95 tables). At
    /// other temperatures L(T) = h_v(T) − h_l(T) with the vapour enthalpy of
    /// the species data (NASA-7) and h_l = c_l T (Kirchhoff's law), so the
    /// energy of the gas and of the parcels close with one property set.
    pub latent_heat: f64,
    /// The temperature of `latent_heat` (K, default 298.15).
    pub latent_heat_temperature: f64,
    /// Surface tension against the gas (N/m), constant; needed with
    /// `[spray.breakup]` (D300).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<f64>,
    /// Dynamic viscosity of the liquid (Pa s), constant; needed with
    /// `[spray.breakup]` (D300).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub viscosity: Option<f64>,
    /// Vapour pressure at the injection temperature (Pa), constant: the
    /// collapse time of the cavities of `kh-act` (D307); without it the
    /// cavities only burst.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour_pressure: Option<f64>,
    /// A liquid of the property library (D320): `"water"`, `"n-heptane"`,
    /// `"n-dodecane"`, `"methanol"`, `"ammonia"` (fits to the NIST WebBook
    /// saturation tables) or `"iso-octane"` (fits to published correlations, see
    /// docs/verification/DATA_SOURCES.md). It
    /// sets the vapour pressure law, the density and the specific heat (at
    /// `property_temperature`) and the latent heat (at
    /// `latent_heat_temperature`); leave `density`, `specific_heat`,
    /// `latent_heat` and `saturation` out with it. It also gives
    /// `surface_tension`, `viscosity` (at `property_temperature`) and
    /// `vapour_pressure` (at `temperature`) of the breakup unless they are
    /// set.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub library: Option<String>,
    /// The temperature (K) of the constant density and specific heat of a
    /// library liquid (default: `temperature`, the injected liquid's).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub property_temperature: Option<f64>,
}

impl Liquid {
    /// The library data of the liquid, if it names one.
    pub fn data(&self) -> Option<&'static foehncraft_kernels::liquids::LiquidData> {
        self.library
            .as_deref()
            .and_then(foehncraft_kernels::liquids::by_name)
    }

    /// Takes the properties of a library liquid (D320): the vapour pressure
    /// law, ρ and c_l at the property temperature and L at
    /// `latent_heat_temperature`. Refuses a library liquid with its own
    /// density, specific heat, latent heat or vapour pressure law.
    pub fn apply_library(&mut self) -> Result<()> {
        let Some(name) = self.library.clone() else {
            if self.property_temperature.is_some() {
                bail!("[spray.liquid] property_temperature needs a library liquid (`library`)");
            }
            return Ok(());
        };
        let Some(d) = foehncraft_kernels::liquids::by_name(&name) else {
            let names: Vec<&str> = foehncraft_kernels::liquids::ALL
                .iter()
                .map(|l| l.name)
                .collect();
            bail!(
                "[spray.liquid] library = \"{name}\" is not a liquid of the library; the liquids are {}",
                names.join(", ")
            );
        };
        let def = Liquid::default();
        let tp = self.property_temperature.unwrap_or(self.temperature);
        if !(tp.is_finite() && tp > 0.0) {
            bail!("[spray.liquid] property_temperature must be positive and finite (K)");
        }
        // a value given in the file must be the default or the library's
        // own (a second application, a re-read of the case)
        for (k, v, dv, lib) in [
            ("density", self.density, def.density, d.density(tp)),
            (
                "specific_heat",
                self.specific_heat,
                def.specific_heat,
                d.specific_heat(tp),
            ),
            (
                "latent_heat",
                self.latent_heat,
                def.latent_heat,
                d.latent_heat(self.latent_heat_temperature),
            ),
        ] {
            if v != dv && v != lib {
                bail!(
                    "[spray.liquid] {k} is given with library = \"{name}\": a library liquid takes it from the library"
                );
            }
        }
        self.density = d.density(tp);
        self.specific_heat = d.specific_heat(tp);
        self.latent_heat = d.latent_heat(self.latent_heat_temperature);
        // the constants of the breakup (D300, D307) unless the file gives
        // them: σ and μ at the property temperature, the vapour pressure at
        // the injected liquid's temperature
        self.surface_tension.get_or_insert(d.surface_tension(tp));
        self.viscosity.get_or_insert(d.viscosity(tp));
        self.vapour_pressure
            .get_or_insert(d.saturation_pressure(self.temperature));
        // water keeps the IAPWS-95 auxiliary equation as its vapour pressure
        self.saturation = if name == "water" {
            Saturation::Water
        } else {
            Saturation::Library
        };
        if self.name == def.name && name != "water" {
            self.name = name;
        }
        Ok(())
    }
}

/// The vapour pressure law of a liquid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Saturation {
    /// Water: Wagner and Pruss (1993), eq. 2.5 of Wagner and Pruss (2002).
    #[default]
    Water,
    /// The Wagner-form fit of the library liquid (`library`, D320); set by
    /// `library`, not written by hand.
    Library,
}

impl Default for Liquid {
    fn default() -> Self {
        Self {
            name: "water".into(),
            density: 998.0,
            specific_heat: 4181.0,
            temperature: 293.15,
            vapour: None,
            saturation: Saturation::Water,
            latent_heat: 2.4417e6,
            latent_heat_temperature: 298.15,
            surface_tension: None,
            viscosity: None,
            vapour_pressure: None,
            library: None,
            property_temperature: None,
        }
    }
}

/// The evaporation model of the droplets (SP5).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum EvaporationModel {
    /// No evaporation (default).
    #[default]
    None,
    /// Classical film theory with the Ranz-Marshall correlations (Spalding
    /// 1953; Ranz and Marshall 1952).
    RanzMarshall,
    /// Abramzon and Sirignano (1989): film thickening by the outflow of
    /// the vapour.
    AbramzonSirignano,
}

/// The phase equilibrium at the droplet surface (D311).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Equilibrium {
    /// Raoult's law with the saturation pressure of the liquid (default):
    /// right at low pressure.
    #[default]
    Raoult,
    /// The Peng-Robinson equation of state: the fugacities of the fuel and
    /// of the ambient gases equal in the surface liquid and the vapour,
    /// the latent heat from the same equation (Spray A, D311, D312, D314).
    PengRobinson,
}

/// `[spray.evaporation.peng_robinson]`: the data of the high-pressure
/// surface equilibrium (D311).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PengRobinson {
    /// The fuel of the built-in high-pressure data (`"n-dodecane"`);
    /// default: the name of `[spray.liquid]`. Not needed when
    /// `critical_temperature`, `critical_pressure`, `acentric_factor` and
    /// `molar_mass` are given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fuel: Option<String>,
    /// Critical temperature of the liquid (K), with the three keys below
    /// instead of `fuel` (then with the κ(ω) of Peng and Robinson).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub critical_temperature: Option<f64>,
    /// Critical pressure of the liquid (Pa).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub critical_pressure: Option<f64>,
    /// Acentric factor of the liquid.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub acentric_factor: Option<f64>,
    /// Molar mass of the liquid (kg/mol).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub molar_mass: Option<f64>,
    /// Mole fractions of the ambient gases far from the droplets, by species
    /// name (N2, O2, CO2, H2O, AR), normalised; their ratios hold in the
    /// vapour at the surface (default `{ N2 = 1.0 }`).
    pub ambient: BTreeMap<String, f64>,
    /// Binary interaction parameters k_ij of the fuel with the gases, by
    /// species name; a gas not listed takes the built-in value of the fuel
    /// (n-dodecane + N2: 0.205, fitted to measured bubble points) or 0.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub k_ij: BTreeMap<String, f64>,
    /// Spacing of the surface table over the droplet temperature (K,
    /// default 1).
    pub table_step: f64,
    /// Critical molar volume of the liquid (m³/mol) for the real-fluid
    /// film, with the four keys above; default Z_c R T_c/p_c with Z_c =
    /// 0.291 − 0.080 ω (Pitzer et al. 1955).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub critical_volume: Option<f64>,
    /// The gas film at the 1/3 state (D313): `real-fluid` (default; the
    /// density and c_p of the Peng-Robinson equation, viscosity and
    /// conductivity with the dense-fluid factors of Chung et al. 1988, the
    /// diffusivity with the factor of Riazi and Whitson 1993) or
    /// `ideal-gas` (the D321 film). Needs `[spray.evaporation] film =
    /// "one-third"`.
    pub film: FilmFluid,
}

/// The fluid model of the gas film with the Peng-Robinson surface (D313).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum FilmFluid {
    /// The Peng-Robinson density and c_p, the dense-fluid transport factors
    /// of Chung et al. (1988) on the kinetic-theory viscosity and
    /// conductivity, the diffusivity with Riazi and Whitson (1993)
    /// (default).
    #[default]
    RealFluid,
    /// The ideal-gas film of D321.
    IdealGas,
}

impl Default for PengRobinson {
    fn default() -> Self {
        Self {
            fuel: None,
            critical_temperature: None,
            critical_pressure: None,
            acentric_factor: None,
            molar_mass: None,
            ambient: BTreeMap::from([("N2".to_string(), 1.0)]),
            k_ij: BTreeMap::new(),
            table_step: 1.0,
            critical_volume: None,
            film: FilmFluid::RealFluid,
        }
    }
}

/// The reference state of the gas film around a droplet at which the
/// evaporation takes its gas properties (D321).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Film {
    /// The 1/3 rule (Hubbard, Denny and Mills 1975; Yuen and Chen 1976):
    /// T_m = T_p + (T_g − T_p)/3, Y_m = Y_s + (Y_g − Y_s)/3, with the
    /// mixture properties of the vapour and the carrier gas from the
    /// species data (kinetic theory) at that state (default).
    #[default]
    OneThird,
    /// The properties of the gas at the droplet as the flow has them (the
    /// SP5 behaviour; the vapour c_p at the mean temperature).
    FarField,
}

/// `[spray.evaporation]` (SP5, D251).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Evaporation {
    /// `none` (default), `ranz-marshall` or `abramzon-sirignano`.
    pub model: EvaporationModel,
    /// The film state of the gas properties: `one-third` (default, the
    /// 1/3 rule with kinetic-theory mixture properties) or `far-field`
    /// (D321).
    pub film: Film,
    /// A sub-step ends when d² would fall by more than this fraction of its
    /// value at the start (default 0.1, D251).
    pub max_mass_change: f64,
    /// A sub-step ends when the droplet temperature would change by more
    /// than this (K, default 2).
    pub max_temperature_change: f64,
    /// A droplet smaller than this evaporates in one sub-step when its life
    /// ends inside it (m, default 1e-6).
    pub min_diameter: f64,
    /// The surface equilibrium: `raoult` (default) or `peng-robinson`
    /// (D311: high ambient pressure, ECN Spray A).
    pub equilibrium: Equilibrium,
    /// The data of `equilibrium = "peng-robinson"`.
    pub peng_robinson: PengRobinson,
}

impl Default for Evaporation {
    fn default() -> Self {
        Self {
            model: EvaporationModel::None,
            film: Film::OneThird,
            max_mass_change: 0.1,
            max_temperature_change: 2.0,
            min_diameter: 1e-6,
            equilibrium: Equilibrium::Raoult,
            peng_robinson: PengRobinson::default(),
        }
    }
}

impl Evaporation {
    /// True when the droplets evaporate.
    pub fn on(&self) -> bool {
        self.model != EvaporationModel::None
    }

    /// The kernel code of the model.
    pub fn code(&self) -> u32 {
        match self.model {
            EvaporationModel::AbramzonSirignano => {
                foehncraft_kernels::evaporation::model::ABRAMZON_SIRIGNANO
            }
            _ => foehncraft_kernels::evaporation::model::RANZ_MARSHALL,
        }
    }
}

/// One injector, `[[injector]]` (D246).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Injector {
    /// Name (in the log and the output).
    pub name: String,
    /// Where the parcels start (m). It must lie inside the mesh. With
    /// `device` and `hole` it may be left out: it is then the hole exit
    /// (plus `offset`, D342).
    #[serde(default = "unset3")]
    #[schemars(required, transform = no_default)]
    pub position: [f64; 3],
    /// Axis of the spray (any length, it is normalised). With `device` and
    /// `hole` it may be left out: it is then the hole axis (D342).
    #[serde(default = "unset3")]
    #[schemars(required, transform = no_default)]
    pub direction: [f64; 3],
    /// The `[[device]]` whose hole this injector is (D342). With `position`
    /// and `direction` given as well, the device is only checked against
    /// them (warning SPR010) and drawn.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device: Option<String>,
    /// The hole of `device` (its name), or `"all"`: one injector per hole of
    /// the device, named `<name>/<hole>`, each with the same keys (the mass
    /// flow and the rate are per hole).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hole: Option<String>,
    /// Added to the hole exit when `position` is computed from the device
    /// (m, case coordinates; for example a nudge into a sector domain).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub offset: Option<[f64; 3]>,
    /// Speed of the droplets at the injector (m/s). With `hole_diameter`
    /// it may be left out: the speed then follows from the mass flow,
    /// U = ṁ/(ρ_l C_a A_hole) (D306).
    #[serde(default)]
    pub speed: f64,
    /// Half angle of the spray cone (degrees); 0 is a straight jet. The
    /// directions are uniform in the cone's solid angle (counter-based random
    /// numbers keyed by the parcel identity, D121).
    #[serde(default)]
    pub half_angle: f64,
    /// Mass flow of the liquid (kg/s), constant; leave it out with `rate`.
    #[serde(default)]
    pub mass_flow: f64,
    /// Droplet diameter (m) when every droplet has the same size; leave it
    /// out with `size`.
    #[serde(default)]
    pub diameter: f64,
    /// Droplet size distribution (D242): Rosin-Rammler or log-normal, as
    /// the distribution of the liquid mass over the diameter. Every parcel
    /// carries the same mass; its diameter is drawn from the distribution
    /// with the counter-based generator keyed by the parcel identity
    /// (D121), so the spray is the same on every run and thread count.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<crate::sizes::SizeDistribution>,
    /// Parcels released per second. A parcel stands for the droplets of
    /// `mass_flow / parcels_per_second` of liquid. Needed in a transient
    /// case; the steady mode (D260) uses `[spray.steady] streams` instead.
    #[serde(default)]
    pub parcels_per_second: f64,
    /// Start of the injection (s).
    #[serde(default)]
    pub start: f64,
    /// End of the injection (s); default: the run's end.
    #[serde(default)]
    pub end: Option<f64>,
    /// Temperature of the injected droplets (K); default: the liquid's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Diameter of the nozzle hole (m), for blob injection (D306): without
    /// `diameter` and `size` the parcels start as blobs of the diameter
    /// √C_a d_hole (Reitz and Diwakar 1987), and without `speed` they leave
    /// at U = ṁ/(ρ_l C_a A_hole). The breakup length of `[spray.breakup]`
    /// is measured in hole diameters.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hole_diameter: Option<f64>,
    /// Area contraction C_a of the jet at the hole exit (0 to 1, default 1;
    /// the effective flow area over the geometric one).
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub area_contraction: f64,
    /// The mass flow over time (D306): pairs [t, ṁ] (s from `start`,
    /// kg/s), linear in between and zero outside; replaces `mass_flow`. A
    /// parcel carries the exact integral of the table over its share of
    /// the injection time, and the injection ends at the table's last time
    /// unless `end` comes first.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rate: Vec<[f64; 2]>,
    /// The share of the injector's liquid that enters the domain (0 to 1,
    /// default 1): a quarter model of a round jet about its axis takes
    /// 0.25. `mass_flow` and `rate` are the whole injector's; the parcels
    /// carry this share of them, and the speed from the hole follows from
    /// the whole flow.
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub flow_share: f64,
    /// Length of the nozzle hole (m), for the nozzle turbulence of
    /// `kh-act` (D307): with `discharge_coefficient` the force balance of
    /// Huh and Gosman (1991) estimates k₀ and ε₀ at the exit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hole_length: Option<f64>,
    /// Discharge coefficient C_d = C_a C_v of the hole (0 to 1, at most
    /// `area_contraction`): the mass flow over that of the ideal Bernoulli
    /// jet, for the nozzle turbulence estimate (D307).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub discharge_coefficient: Option<f64>,
    /// Loss coefficient K_c of the inlet of the hole, for the nozzle
    /// turbulence estimate (D307; default 0.5, the textbook value of a
    /// sharp-edged pipe entrance; a rounded inlet loses less).
    #[serde(default = "half", skip_serializing_if = "is_half")]
    pub inlet_loss: f64,
    /// Turbulent kinetic energy k₀ of the liquid at the hole exit
    /// (m²/s², with `nozzle_epsilon`), for example from a simulation of
    /// the nozzle flow; replaces the estimate (D307).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nozzle_k: Option<f64>,
    /// Its dissipation rate ε₀ (m²/s³, with `nozzle_k`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nozzle_epsilon: Option<f64>,
    /// Droplets measured in a plane across the spray (D322), for example by
    /// phase Doppler anemometry: a file (relative to the file that names it)
    /// of the columns `r`, the distance from the axis, and `d`, the
    /// diameter, in metres, `u_axial` and `u_radial` in m/s and, optionally,
    /// `u_tangential` in m/s and `weight`, the share of the liquid mass flow that the row stands
    /// for (any unit; equal shares without it). A parcel takes the size and
    /// velocity of one row, drawn by mass with the counter-based generator
    /// keyed by the parcel identity (D121), and starts at its radius on a
    /// random azimuth in the plane through `position` normal to `direction`,
    /// so the measured correlation of size, velocity and place is kept.
    /// Replaces `speed`, `half_angle`, `diameter` and `size`; `mass_flow`
    /// is the liquid through the whole plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub samples: Option<PathBuf>,
    /// The sector of the azimuth that the sampled parcels start in
    /// (degrees, default 360), for a model of part of a round spray between
    /// symmetry planes: the azimuth runs from the first global axis least
    /// aligned with `direction` (x for a spray along z) towards `direction`
    /// × that axis (y). `mass_flow` stays that of the whole plane: give
    /// `flow_share` = sector/360 with it.
    #[serde(default = "full_turn", skip_serializing_if = "is_full_turn")]
    pub sector: f64,
    /// The `nozzle.json` of a run through the hole (`[[output.nozzle]]`,
    /// step 36, CV4; relative to the file that names it): gives the keys
    /// left out here: `hole_diameter`, `area_contraction`, `mass_flow` (with
    /// neither `mass_flow` nor `rate`), and for the breakup
    /// `nozzle_k` and `nozzle_epsilon` (without `hole_length`) or
    /// `discharge_coefficient` (with it). A key given here wins.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nozzle_file: Option<PathBuf>,
    /// The hole of `nozzle_file` (default: its only one, else the one named
    /// as the device hole of the injector).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nozzle_name: Option<String>,
    /// The course of the injection as a share of the mass flow of
    /// `nozzle_file` (CV4): pairs [t, share] (s from `start`), as `rate`
    /// but with the full flow as 1; needs `nozzle_file` and replaces
    /// `rate`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rate_shape: Vec<[f64; 2]>,
    /// The hole of `nozzle_file`, read with the case.
    #[serde(skip)]
    #[schemars(skip)]
    pub nozzle: Option<std::sync::Arc<crate::nozzle::NozzleRecord>>,
    /// The rows of `samples`, read with the case.
    #[serde(skip)]
    #[schemars(skip)]
    pub sample_data: Option<std::sync::Arc<Samples>>,
}

/// One measured droplet of a sample table (D322).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Distance from the axis (m).
    pub r: f64,
    /// Diameter (m).
    pub d: f64,
    /// Axial, radial and tangential velocity (m/s).
    pub u: [f64; 3],
}

/// The rows of a sample table and their cumulative mass shares (D322).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Samples {
    /// The droplets, in the order of the file.
    pub rows: Vec<Sample>,
    /// The cumulative mass share up to and including each row (the last
    /// one is 1).
    pub cumulative: Vec<f64>,
}

impl Samples {
    /// Reads a sample table from a file.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("samples {}: {e}", path.display()))?;
        Self::parse(&text).map_err(|e| anyhow::anyhow!("samples {}: {e}", path.display()))
    }

    /// Parses a sample table: a header that names the columns, then one
    /// row per droplet; commas or white space separate the values and `#`
    /// starts a comment.
    pub fn parse(text: &str) -> Result<Self> {
        let mut lines = text
            .lines()
            .map(|l| l.split('#').next().unwrap_or("").trim())
            .enumerate()
            .filter(|(_, l)| !l.is_empty());
        let split = |l: &str| -> Vec<String> {
            l.split(|c: char| c == ',' || c.is_whitespace())
                .filter(|s| !s.is_empty())
                .map(str::to_string)
                .collect()
        };
        let Some((_, head)) = lines.next() else {
            bail!("the file is empty");
        };
        let names = split(head);
        let col = |n: &str| names.iter().position(|h| h == n);
        let need = |n: &str| {
            col(n).ok_or_else(|| anyhow::anyhow!("the header names no column `{n}` (r, d, u_axial, u_radial, and optionally u_tangential, weight)"))
        };
        let (ir, id, ia, irad) = (need("r")?, need("d")?, need("u_axial")?, need("u_radial")?);
        let (it, iw) = (col("u_tangential"), col("weight"));
        for h in &names {
            if !["r", "d", "u_axial", "u_radial", "u_tangential", "weight"].contains(&h.as_str()) {
                bail!("unknown column `{h}`");
            }
        }
        let mut rows = Vec::new();
        let mut cumulative = Vec::new();
        let mut sum = 0.0;
        for (k, l) in lines {
            let v: Vec<f64> = split(l)
                .iter()
                .map(|x| x.parse::<f64>())
                .collect::<std::result::Result<_, _>>()
                .map_err(|e| anyhow::anyhow!("line {}: {e}", k + 1))?;
            if v.len() != names.len() {
                bail!(
                    "line {}: {} values for {} columns",
                    k + 1,
                    v.len(),
                    names.len()
                );
            }
            if !v.iter().all(|x| x.is_finite()) {
                bail!("line {}: the values must be finite", k + 1);
            }
            let s = Sample {
                r: v[ir],
                d: v[id],
                u: [v[ia], v[irad], it.map_or(0.0, |i| v[i])],
            };
            if s.r < 0.0 {
                bail!("line {}: r must be zero or positive (m)", k + 1);
            }
            if s.d <= 0.0 {
                bail!("line {}: d must be positive (m)", k + 1);
            }
            let w = iw.map_or(1.0, |i| v[i]);
            if w < 0.0 {
                bail!("line {}: weight must be zero or positive", k + 1);
            }
            sum += w;
            rows.push(s);
            cumulative.push(sum);
        }
        if rows.is_empty() || sum <= 0.0 {
            bail!("the table holds no droplet with a positive weight");
        }
        for c in &mut cumulative {
            *c /= sum;
        }
        *cumulative.last_mut().unwrap() = 1.0;
        Ok(Self { rows, cumulative })
    }

    /// The row of the uniform number `u` in [0, 1): the first row whose
    /// cumulative share exceeds `u` (rows of zero weight are never drawn).
    pub fn pick(&self, u: f64) -> &Sample {
        let i = self.cumulative.partition_point(|&c| c <= u);
        &self.rows[i.min(self.rows.len() - 1)]
    }
}

fn full_turn() -> f64 {
    360.0
}

fn is_full_turn(x: &f64) -> bool {
    *x == 360.0
}

/// An injector key left out: computed from a device (D342) or refused.
fn unset3() -> [f64; 3] {
    [f64::NAN; 3]
}

/// Required in the key reference (an injector without a device needs it).
fn no_default(s: &mut schemars::Schema) {
    s.remove("default");
}

fn one() -> f64 {
    1.0
}

fn half() -> f64 {
    0.5
}

fn is_half(x: &f64) -> bool {
    *x == 0.5
}

/// The linear piece `w` of a rate table at `t`.
fn piece(w: &[[f64; 2]], t: f64) -> f64 {
    let ([t0, m0], [t1, m1]) = (w[0], w[1]);
    if t1 <= t0 {
        return m1;
    }
    m0 + (m1 - m0) * (t - t0) / (t1 - t0)
}

fn is_one(x: &f64) -> bool {
    *x == 1.0
}

impl Default for Injector {
    fn default() -> Self {
        Self {
            name: String::new(),
            position: [0.0; 3],
            direction: [1.0, 0.0, 0.0],
            device: None,
            hole: None,
            offset: None,
            speed: 0.0,
            half_angle: 0.0,
            mass_flow: 0.0,
            diameter: 0.0,
            size: None,
            parcels_per_second: 0.0,
            start: 0.0,
            end: None,
            temperature: None,
            hole_diameter: None,
            area_contraction: 1.0,
            rate: Vec::new(),
            flow_share: 1.0,
            hole_length: None,
            discharge_coefficient: None,
            inlet_loss: 0.5,
            nozzle_k: None,
            nozzle_epsilon: None,
            samples: None,
            sector: 360.0,
            nozzle_file: None,
            nozzle_name: None,
            rate_shape: Vec::new(),
            nozzle: None,
            sample_data: None,
        }
    }
}

impl Injector {
    /// Reads `nozzle_file` and fills the keys left out (CV4).
    fn apply_nozzle(&mut self) -> Result<()> {
        let Some(path) = &self.nozzle_file else {
            if self.nozzle_name.is_some() || !self.rate_shape.is_empty() {
                bail!("nozzle_name and rate_shape need nozzle_file");
            }
            return Ok(());
        };
        let file = crate::nozzle::NozzleFile::read(path)?;
        let r = file.pick(self.nozzle_name.as_deref(), &self.name)?.clone();
        self.apply_record(r)
    }

    /// Fills the keys left out from a hole of a nozzle run (CV4).
    pub fn apply_record(&mut self, r: crate::nozzle::NozzleRecord) -> Result<()> {
        if self.hole_diameter.is_none() {
            self.hole_diameter = Some(r.hole_diameter);
        }
        if is_one(&self.area_contraction) {
            self.area_contraction = r.area_contraction.min(1.0);
        }
        if !self.rate_shape.is_empty() {
            if !self.rate.is_empty() || self.mass_flow != 0.0 {
                bail!("give rate_shape or one of rate and mass_flow, not both");
            }
            if self
                .rate_shape
                .iter()
                .any(|[_, s]| !(s.is_finite() && *s >= 0.0))
            {
                bail!("the shares of rate_shape must be zero or positive");
            }
            self.rate = self
                .rate_shape
                .iter()
                .map(|&[t, s]| [t, s * r.mass_flow])
                .collect();
            // (the resolved case holds the rate itself)
            self.rate_shape.clear();
        } else if self.rate.is_empty() && self.mass_flow == 0.0 {
            self.mass_flow = r.mass_flow;
        }
        // the turbulence at the exit: that of the run, or the estimate of
        // Huh and Gosman where the user gives the hole length
        if self.hole_length.is_some() {
            if self.discharge_coefficient.is_none() {
                self.discharge_coefficient = Some(r.discharge_coefficient);
            }
        } else if self.nozzle_k.is_none()
            && self.nozzle_epsilon.is_none()
            && self.discharge_coefficient.is_none()
        {
            self.nozzle_k = r.k;
            self.nozzle_epsilon = r.epsilon;
        }
        self.nozzle = Some(std::sync::Arc::new(r));
        Ok(())
    }

    /// The mass flow at time `t` since the start of the injection (kg/s).
    pub fn mass_flow_at(&self, t: f64) -> f64 {
        if self.rate.is_empty() {
            return self.mass_flow;
        }
        let r = &self.rate;
        if t < r[0][0] || t > r[r.len() - 1][0] {
            return 0.0;
        }
        for w in r.windows(2) {
            if t <= w[1][0] {
                return piece(w, t);
            }
        }
        r[r.len() - 1][1]
    }

    /// The liquid injected between `a` and `b` (s since the start of the
    /// injection, kg): the exact integral of the rate table (trapezoids of
    /// the linear pieces), or ṁ (b − a) at a constant mass flow.
    pub fn mass_between(&self, a: f64, b: f64) -> f64 {
        if self.rate.is_empty() {
            return self.mass_flow * (b - a);
        }
        let mut m = 0.0;
        for w in self.rate.windows(2) {
            let (t0, t1) = (w[0][0], w[1][0]);
            let lo = a.max(t0);
            let hi = b.min(t1);
            if hi > lo {
                m += 0.5 * (piece(w, lo) + piece(w, hi)) * (hi - lo);
            }
        }
        m
    }

    /// The end of the injection (s): `end`, else the last time of the rate
    /// table, else never.
    pub fn end_time(&self) -> f64 {
        let table = self
            .rate
            .last()
            .map_or(f64::INFINITY, |r| self.start + r[0]);
        self.end.unwrap_or(f64::INFINITY).min(table)
    }

    /// The flow area of the jet at the hole exit, C_a π d²/4 (m²), with a
    /// hole diameter.
    pub fn flow_area(&self) -> Option<f64> {
        self.hole_diameter
            .map(|d| self.area_contraction * std::f64::consts::PI * 0.25 * d * d)
    }

    /// The blob diameter √C_a d_hole (m), with a hole diameter.
    pub fn blob_diameter(&self) -> Option<f64> {
        self.hole_diameter.map(|d| self.area_contraction.sqrt() * d)
    }

    /// The turbulence of the liquid at the hole exit for the jet speed `u`
    /// (D307): `nozzle_k` and `nozzle_epsilon`, else the estimate of Huh
    /// and Gosman from the hole length and the discharge coefficient.
    pub fn nozzle_turbulence(&self, u: f64) -> Option<NozzleTurbulence> {
        if let (Some(k0), Some(eps0)) = (self.nozzle_k, self.nozzle_epsilon) {
            return Some(NozzleTurbulence { k0, eps0 });
        }
        NozzleTurbulence::huh_gosman(
            u,
            self.hole_length?,
            self.hole_diameter?,
            self.discharge_coefficient?,
            self.inlet_loss,
        )
    }

    /// The cavity of the hole (D307) for a liquid of density `rho_l` and
    /// vapour pressure `p_v`, when the jet is contracted (C_a < 1).
    pub fn cavitation(&self, rho_l: f64, p_v: Option<f64>) -> Option<Cavitation> {
        Cavitation::of(0.5 * self.hole_diameter?, self.area_contraction, rho_l, p_v)
    }
}

/// The breakup model of the drops (SP6, D300).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum BreakupModel {
    /// The drops keep their size (default).
    #[default]
    None,
    /// Kelvin-Helmholtz stripping of the injected blobs into child parcels
    /// and of the drops in place, Rayleigh-Taylor breakup beyond the
    /// breakup length (Reitz 1987; Patterson and Reitz 1998; Beale and
    /// Reitz 1999), D301, D302.
    KhRt,
    /// KH-RT whose blobs are also stripped by the turbulence and the
    /// cavitation the nozzle leaves in the liquid (Som and Aggarwal 2010,
    /// D307): the mechanism with the largest ratio of length to time scale
    /// strips the blob; needs the nozzle turbulence of each hole (D307).
    KhAct,
}

/// The drag law of the drops (D303).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DragLaw {
    /// A rigid sphere (Schiller and Naumann 1935; default).
    #[default]
    Sphere,
    /// The drag of a distorted drop, C_D = C_D,sphere (1 + 2.632 y) with the
    /// TAB distortion y of every parcel (O'Rourke and Amsden 1987; Liu,
    /// Mather and Reitz 1993).
    Dynamic,
    /// The Corrected Distortion model of Nguyen, Dahms, Pickett and
    /// Tagliante (2022) on the same TAB distortion (SA4, D316): the drag of
    /// a viscous sphere (Feng and Michaelides 2001) with the shape ratio of
    /// a spheroid (Richter and Nikrityuk 2012), and the same corrections
    /// with the larger surface on the heat and mass transfer. Needs
    /// `[spray.liquid] viscosity` (or a library liquid).
    CorrectedDistortion,
}

/// `[spray.breakup]` (SP6, D300 to D305): the breakup of the drops and the
/// drag of distorted drops. The constants are those of the model papers by
/// default; a validation case calibrates `b1` against its measurements.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Breakup {
    /// `none` (default), `kh-rt` or `kh-act`.
    pub model: BreakupModel,
    /// `sphere` (default), `dynamic` or `corrected-distortion`.
    pub drag: DragLaw,
    /// KH child size constant B₀: r_c = B₀ Λ (default 0.61, Reitz 1987).
    pub b0: f64,
    /// KH time constant B₁: τ = 3.726 B₁ a/(Λ Ω) (default 10, Reitz
    /// 1987); it stands for the disturbance level the nozzle leaves on the
    /// jet and is the constant a validation case calibrates.
    pub b1: f64,
    /// RT size constant C_RT: the drops break into drops of the diameter
    /// C_RT Λ_RT (default 1).
    pub c_rt: f64,
    /// RT time constant C_τ: the wave grows for C_τ/Ω_RT (default 1).
    pub c_tau: f64,
    /// Breakup length constant C_bl: RT acts beyond L_b = C_bl (ρ_l/ρ_g)^½
    /// d_hole from the injector (default B₁/2, Beale and Reitz 1999).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub breakup_length: Option<f64>,
    /// A blob sheds a child parcel whenever its stripped liquid reaches
    /// this share of its injected liquid (default 0.03, Patterson and Reitz
    /// 1998).
    pub shed_fraction: f64,
    /// `kh-act`: the rate constant C_T,CAV of the turbulence and cavitation
    /// stripping, da/dt = −C_T,CAV L/τ (default 1, D307).
    pub c_tcav: f64,
}

impl Default for Breakup {
    fn default() -> Self {
        Self {
            model: BreakupModel::None,
            drag: DragLaw::Sphere,
            b0: 0.61,
            b1: 10.0,
            c_rt: 1.0,
            c_tau: 1.0,
            breakup_length: None,
            shed_fraction: 0.03,
            c_tcav: 1.0,
        }
    }
}

impl Breakup {
    /// True when the drops break up.
    pub fn on(&self) -> bool {
        self.model != BreakupModel::None
    }

    /// True when the nozzle turbulence and cavitation strip the blobs
    /// (KH-ACT, D307).
    pub fn act(&self) -> bool {
        self.model == BreakupModel::KhAct
    }

    /// True when the parcels carry the TAB distortion (dynamic drag or the
    /// Corrected Distortion model).
    pub fn distortion(&self) -> bool {
        self.drag != DragLaw::Sphere
    }

    /// True for the Corrected Distortion model (SA4, D316).
    pub fn corrected(&self) -> bool {
        self.drag == DragLaw::CorrectedDistortion
    }

    /// True when the surface tension and viscosity are needed.
    pub fn needs_properties(&self) -> bool {
        self.on() || self.distortion()
    }

    /// The breakup length constant C_bl.
    pub fn c_bl(&self) -> f64 {
        self.breakup_length.unwrap_or(0.5 * self.b1)
    }
}

/// The collision model of the drops (D331).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum CollisionModel {
    /// The drops do not collide (default).
    #[default]
    None,
    /// No-time-counter sampling of the colliding pairs of a cell (Schmidt
    /// and Rutland 2000, J. Comput. Phys. 164) with the outcomes of
    /// O'Rourke (1981): coalescence below the critical impact parameter,
    /// grazing separation above it.
    Ntc,
}

/// What a collision of two drops gives (D378).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
pub enum CollisionOutcomes {
    /// O'Rourke (1981): coalescence below the critical impact parameter,
    /// grazing separation above it (default).
    #[default]
    #[serde(rename = "orourke")]
    ORourke,
    /// Post and Abraham (2002, Int. J. Multiphase Flow 28): bouncing below
    /// the Weber number of Estrade et al. (1999), reflexive separation of
    /// near head-on collisions above that of Ashgriz and Poo (1990),
    /// otherwise O'Rourke.
    #[serde(rename = "post")]
    Post,
}

/// `[spray.collision]` (D331): collisions of the drops of two parcels in
/// the same cell, at the end of every time step. Mass, momentum and
/// enthalpy of the liquid are kept exactly; the injected blobs of the
/// breakup model do not collide (they stand for the liquid core).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Collision {
    /// `none` (default) or `ntc`.
    pub model: CollisionModel,
    /// Coalescence: `true` (default) lets the drops below the critical
    /// impact parameter merge; `false` makes every collision a grazing
    /// separation (a check of the sampling).
    pub coalescence: bool,
    /// The outcomes (D378): `orourke` (default) or `post` (with bouncing
    /// and reflexive separation).
    pub outcomes: CollisionOutcomes,
    /// The edge of the collision cells (m, D379): the drops meet in cubes
    /// of this size, turned and shifted at random every step (Hou and
    /// Schmidt 2006), instead of in the cells of the flow mesh (unset,
    /// default).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell: Option<f64>,
}

impl Default for Collision {
    fn default() -> Self {
        Self {
            model: CollisionModel::None,
            coalescence: true,
            outcomes: CollisionOutcomes::ORourke,
            cell: None,
        }
    }
}

impl Collision {
    /// True when the drops collide.
    pub fn on(&self) -> bool {
        self.model != CollisionModel::None
    }
}

/// `[spray]`: the Lagrangian parcels of the case.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct SpraySection {
    /// A file with the injectors and the liquid (`[[injector]]` and
    /// `[liquid]`, D246), relative to the case file. The tables of the file
    /// are read into the case (`case.resolved.toml` holds them inline);
    /// defining `injector` or `liquid` in the case as well is an error
    /// (D114).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub include: Option<PathBuf>,
    /// The liquid of the parcels.
    pub liquid: Liquid,
    /// The injectors.
    #[serde(rename = "injector", skip_serializing_if = "Vec::is_empty")]
    pub injectors: Vec<Injector>,
    /// The injector and nozzle devices (D340): mounted frames with their
    /// holes, which injectors may name.
    #[serde(rename = "device", skip_serializing_if = "Vec::is_empty")]
    pub devices: Vec<crate::device::Device>,
    /// The case is older than format 0.8: a surface file without `scale`
    /// in the included file is in metres (D589).
    #[serde(skip)]
    pub surfaces_in_metres: bool,
    /// Injectors whose own position or direction is far from the device
    /// hole they name (D342), for the warning SPR010 of the run.
    #[serde(skip)]
    #[schemars(skip)]
    pub device_warnings: Vec<String>,
    /// What a parcel does at a wall (default `stick`).
    pub wall_mode: BoundaryMode,
    /// Restitution of the normal velocity at `rebound` boundaries.
    pub restitution_normal: f64,
    /// Restitution of the tangential velocity at `rebound` boundaries.
    pub restitution_tangential: f64,
    /// Behaviour per boundary.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub boundary: BTreeMap<String, SprayBoundary>,
    /// Largest path of a parcel in one sub-step in cell sizes (the gas
    /// state is taken at the start of the sub-step; default 0.5).
    pub max_courant: f64,
    /// Largest number of sub-steps of one parcel in one time step (default
    /// 100000); a parcel that needs more is counted as lost. When 100 of
    /// them (more with a smaller limit) do in one two-way pass, gas and
    /// drops have diverged and the run stops with `RUN014`.
    pub max_substeps: usize,
    /// Who follows the parcels: `host` (default) or `kernel`, the kernel on
    /// the flow device for the sprays it covers (the same numbers; slower
    /// than the host where measured).
    #[serde(skip_serializing_if = "Tracker::is_host")]
    pub tracker: Tracker,
    /// A parcel file `spray/parcels_<step>.vtkhdf` every this many time
    /// steps (default 0: only at the end of the run).
    pub write_every: usize,
    /// Liquid penetration (D265): the share of an injector's liquid mass in
    /// the flow that lies within the penetration length (default 0.95).
    pub penetration_fraction: f64,
    /// How the penetration length is measured from the injector: `axial`
    /// (along the injector axis, default) or `radial` (straight distance).
    pub penetration: Penetration,
    /// The coupling of the parcels with the gas (SP2, D247 to D252).
    pub coupling: Coupling,
    /// Turbulent dispersion of the parcels (D243): `none` (default) or
    /// `eddy-lifetime` (Gosman and Ioannides 1983); `random-walk` follows
    /// behind the same key. Needs a turbulence model.
    pub dispersion: Dispersion,
    /// The steady spray mode (D260, SP2s): the keys of a case without
    /// `[time]` (the defaults when the table is left out); refused in a
    /// transient case.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub steady: Option<Steady>,
    /// The evaporation of the droplets (SP5).
    pub evaporation: Evaporation,
    /// The breakup of the drops and the drag of distorted drops (SP6).
    pub breakup: Breakup,
    /// The collisions of the drops (D331).
    pub collision: Collision,
    /// The diagnostics of the Engine Combustion Network modelling standard
    /// (D315): liquid length from the projected liquid volume and vapour
    /// penetration, per injector in `spray.csv` and `result.json`; off
    /// without the table.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ecn: Option<Ecn>,
    /// Wet solid particles instead of droplets (sugar drying, variant A):
    /// each parcel carries a solid core with a film of water and dissolved
    /// solid (`foehncraft_kernels::wet_particle`). `[spray.liquid]` is then
    /// the film water and the injector diameters are those of the cores.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wet_solid: Option<WetSolid>,
    /// Dense gas-solid flow (sugar drying, variant B; the multiphase
    /// particle-in-cell method); off without the table.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dense: Option<DenseFlow>,
    /// Beds of particles at the start of the run.
    #[serde(rename = "fill", skip_serializing_if = "Vec::is_empty")]
    pub fills: Vec<Fill>,
}

/// The drag law of a dense flow (`foehncraft_kernels::dense_bed`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DenseDrag {
    /// Ergun (1952) in the dense and Wen and Yu (1966) in the dilute flow,
    /// joined smoothly at a solids share of 0.2 (default).
    #[default]
    Gidaspow,
    /// Wen and Yu (1966) at every solids share.
    WenYu,
    /// Beetstra, van der Hoef and Kuipers (2007), from lattice-Boltzmann
    /// runs with equal spheres.
    Beetstra,
    /// Ergun (1952) at every solids share (a packed bed).
    Ergun,
}

impl DenseDrag {
    /// The law of the kernel.
    pub fn code(self) -> u32 {
        use foehncraft_kernels::dense_bed::law;
        match self {
            Self::Gidaspow => law::GIDASPOW,
            Self::WenYu => law::WEN_YU,
            Self::Beetstra => law::BEETSTRA,
            Self::Ergun => law::ERGUN,
        }
    }
}

/// The heat and vapour transfer of a particle in a dense flow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum DenseTransfer {
    /// Gunn (1978), for packed to dilute flow (default).
    #[default]
    Gunn,
    /// The single sphere of Ranz and Marshall (1952).
    RanzMarshall,
}

/// `[spray.dense]`: dense gas-solid flow by the multiphase particle-in-cell
/// method (sugar drying, variant B): fluidised beds, packed layers. The
/// particles take room from the gas, feel the drag of a crowd, push each
/// other apart near close packing and lose their velocity fluctuations by
/// collisions. Needs a transient case with `[spray.coupling] mode =
/// "two-way"` and `[energy] density = "variable"`; `liquid_volume =
/// "displaces-gas"` goes with it by itself.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct DenseFlow {
    /// The drag law: `gidaspow` (default), `wen-yu`, `beetstra` or `ergun`.
    pub drag: DenseDrag,
    /// Heat and vapour transfer: `gunn` (default) or `ranz-marshall`.
    pub transfer: DenseTransfer,
    /// The solids share of close packing (default 0.63, spheres poured at
    /// random). The stress holds the particles below it; a crowded cell can
    /// pass it by some per cent for a few steps.
    pub close_packing: f64,
    /// The constant P_s of the particle stress P_s φ^β/(φ_cp − φ) (Pa,
    /// default 10): larger values keep a resting bed looser.
    pub stress_constant: f64,
    /// Its exponent β (default 3; 2 to 5 in the literature).
    pub stress_exponent: f64,
    /// Restitution of the collisions between particles (default 0.9);
    /// 1: no damping.
    pub restitution: f64,
}

impl Default for DenseFlow {
    fn default() -> Self {
        Self {
            drag: DenseDrag::Gidaspow,
            transfer: DenseTransfer::Gunn,
            close_packing: 0.63,
            stress_constant: 10.0,
            stress_exponent: 3.0,
            restitution: 0.9,
        }
    }
}

/// `[[spray.fill]]`: particles that lie in a box at the start of the run (a
/// bed), at rest and evenly spread. They count as injected.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Fill {
    /// Lower corner of the box (m); the cells with their centre in the box
    /// are filled.
    pub lower: [f64; 3],
    /// Upper corner of the box (m).
    pub upper: [f64; 3],
    /// The share of the volume the particles fill.
    pub solid_fraction: f64,
    /// Parcels per cell (default 10).
    #[serde(default = "ten")]
    pub parcels_per_cell: u32,
    /// Diameter (m) when all have the same size; leave it out with `size`.
    #[serde(default)]
    pub diameter: f64,
    /// Size distribution by mass, as for an injector.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<crate::sizes::SizeDistribution>,
    /// Temperature (K); default: that of the liquid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Moisture of wet solids at the start (wet basis); default:
    /// `[spray.wet_solid] moisture`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub moisture: Option<f64>,
}

fn ten() -> u32 {
    10
}

/// The drying kinetics of wet solid parcels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum WetKinetics {
    /// Film physics of sucrose (default): Norrish water activity of the
    /// film, solubility, crystallisation onto the core with the WLF
    /// mobility, Gordon-Taylor glass transition.
    #[default]
    Film,
    /// Characteristic drying curve (van Meel 1958).
    Cdc,
    /// Reaction engineering approach (Chen and Xie 1997).
    Rea,
}

/// The film of the fed particles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum FeedFilm {
    /// Saturated sucrose solution at the feed temperature (default; sugar
    /// from the centrifuges).
    #[default]
    Saturated,
    /// Pure water (any material; with `cdc` and `rea`).
    Water,
    /// Droplets of solution without a core (spray drying): the drawn
    /// diameter is the droplet's, `solids` its mass fraction of dissolved
    /// solid; they dry to amorphous particles.
    Solution,
}

/// `[spray.wet_solid]`: wet solid parcels (sugar drying, variant A). The
/// defaults are those of sucrose crystals
/// (`foehncraft_kernels::wet_particle::WetMaterial::sucrose`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct WetSolid {
    /// `film` (default), `cdc` or `rea`.
    pub kinetics: WetKinetics,
    /// Moisture of the fed particles, wet basis (kg water per kg particle,
    /// default 0.01).
    pub moisture: f64,
    /// The film of the fed particles: `saturated` (default), `water` or
    /// `solution` (droplets of solution without a core; `moisture` does
    /// not apply).
    pub film: FeedFilm,
    /// `film = "solution"`: mass fraction of the dissolved solid in the fed
    /// droplets (default 0.3).
    pub solids: f64,
    /// Density of the core (kg/m³, default 1588).
    pub core_density: f64,
    /// Specific heat of the core and of the dissolved solid (J/(kg K),
    /// default 1250).
    pub core_specific_heat: f64,
    /// Apparent density of the dissolved solid (kg/m³, default 1590).
    pub dissolved_density: f64,
    /// Heat of solution released on crystallisation (J/kg, default 1e4).
    pub dissolution_heat: f64,
    /// Crystallisation rate constant at the reference temperature
    /// (kg/(m² s) per unit supersaturation in mass fraction, default
    /// 0.016).
    pub crystallisation_rate: f64,
    /// Activation energy of the crystallisation (J/mol, default 5e4).
    pub crystallisation_activation: f64,
    /// Reference temperature of the crystallisation rate (K, default
    /// 343.15).
    pub crystallisation_temperature: f64,
    /// Order of the crystallisation in the supersaturation (default 1).
    pub crystallisation_order: f64,
    /// Glass transition of the dry solid (K, default 335).
    pub glass_transition: f64,
    /// Gordon-Taylor constant (default 4.7).
    pub gordon_taylor: f64,
    /// The sticky point above the glass transition (K, default 10).
    pub sticky_temperature_difference: f64,
    /// Smallest film mass per core mass that can be sticky (default 1e-4).
    pub sticky_film: f64,
    /// Critical moisture of `cdc` (and the decay scale of the default
    /// `rea` curve), dry basis (default 0.01).
    pub critical_moisture: f64,
    /// `cdc`: the normalised drying curve f(Φ) as [Φ, f] points, Φ
    /// ascending in (0, 1); empty: f = Φ.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub cdc_curve: Vec<[f64; 2]>,
    /// `rea`: ΔE_v/ΔE_v,∞ as [X − X_eq, ratio] points, ascending; empty:
    /// exp(−(X − X_eq)/critical_moisture).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub rea_curve: Vec<[f64; 2]>,
    /// Sorption isotherm of `cdc` and `rea` as GAB [X_m, C, K] (default
    /// [0.002, 10, 0.9]); `isotherm_table` replaces it.
    pub isotherm_gab: [f64; 3],
    /// Sorption isotherm as [a_w, X] points, a_w ascending.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub isotherm_table: Vec<[f64; 2]>,
    /// Shrinkage of drying droplets as [X, D/D₀] points, X (dry basis)
    /// ascending, D₀ the feed diameter: the outer diameter never falls
    /// below D₀ times the curve (a shell that stops shrinking); empty: the
    /// volume of core and film alone.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub shrinkage_curve: Vec<[f64; 2]>,
    /// Particles that hit a `rebound` wall while sticky stay there as a
    /// deposit (default false: they rebound, and only the hit is counted).
    pub capture_sticky: bool,
    /// Particles that hit a `rebound` wall slower than this normal speed
    /// (m/s) stay there as a deposit (default 0: none).
    pub capture_speed: f64,
}

impl Default for WetSolid {
    fn default() -> Self {
        let m = foehncraft_kernels::wet_particle::WetMaterial::sucrose();
        Self {
            kinetics: WetKinetics::Film,
            moisture: 0.01,
            film: FeedFilm::Saturated,
            solids: 0.3,
            core_density: m.rho_core,
            core_specific_heat: m.cp_core,
            dissolved_density: m.rho_dissolved,
            dissolution_heat: m.dissolution_heat,
            crystallisation_rate: m.cr_rate,
            crystallisation_activation: m.cr_activation,
            crystallisation_temperature: m.cr_t_ref,
            crystallisation_order: m.cr_order,
            glass_transition: m.tg_solid,
            gordon_taylor: m.gordon_taylor,
            sticky_temperature_difference: m.sticky_dt,
            sticky_film: m.sticky_film,
            critical_moisture: m.x_critical,
            cdc_curve: Vec::new(),
            rea_curve: Vec::new(),
            isotherm_gab: [0.002, 10.0, 0.9],
            isotherm_table: Vec::new(),
            shrinkage_curve: Vec::new(),
            capture_sticky: false,
            capture_speed: 0.0,
        }
    }
}

impl WetSolid {
    /// Checks the table (`spray` is the context of the messages).
    pub fn validate(&self, spray: &SpraySection) -> Result<()> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        let key = "[spray.wet_solid]";
        if !(self.moisture >= 0.0 && self.moisture < 0.5) {
            bail!("{key} moisture must be in [0, 0.5) (wet basis)");
        }
        for (n, v) in [
            ("core_density", self.core_density),
            ("core_specific_heat", self.core_specific_heat),
            ("dissolved_density", self.dissolved_density),
            (
                "crystallisation_temperature",
                self.crystallisation_temperature,
            ),
            ("crystallisation_order", self.crystallisation_order),
            ("glass_transition", self.glass_transition),
            ("gordon_taylor", self.gordon_taylor),
            ("critical_moisture", self.critical_moisture),
        ] {
            if !pos(v) {
                bail!("{key} {n} must be positive and finite");
            }
        }
        for (n, v) in [
            ("dissolution_heat", self.dissolution_heat),
            ("crystallisation_rate", self.crystallisation_rate),
            (
                "crystallisation_activation",
                self.crystallisation_activation,
            ),
            (
                "sticky_temperature_difference",
                self.sticky_temperature_difference,
            ),
            ("sticky_film", self.sticky_film),
        ] {
            if !(v.is_finite() && v >= 0.0) {
                bail!("{key} {n} must be finite and not negative");
            }
        }
        if self.kinetics != WetKinetics::Film && self.film == FeedFilm::Saturated {
            bail!(
                "{key} kinetics = \"cdc\" or \"rea\" does not crystallise the film: set film = \"water\" \
                 or \"solution\""
            );
        }
        if !(self.solids > 0.0 && self.solids < 1.0) {
            bail!("{key} solids must be in (0, 1) (mass fraction of the fed solution)");
        }
        if !(self.capture_speed.is_finite() && self.capture_speed >= 0.0) {
            bail!("{key} capture_speed must be finite and not negative (m/s)");
        }
        if self
            .shrinkage_curve
            .iter()
            .any(|q| !(q[0] >= 0.0 && q[1] > 0.0 && q[1] <= 1.0))
        {
            bail!("{key} shrinkage_curve needs [X, D/D0] points with X >= 0 and 0 < D/D0 <= 1");
        }
        let ascending = |p: &[[f64; 2]]| p.windows(2).all(|w| w[1][0] > w[0][0]);
        if !ascending(&self.cdc_curve)
            || !ascending(&self.rea_curve)
            || !ascending(&self.shrinkage_curve)
        {
            bail!("{key} cdc_curve, rea_curve and shrinkage_curve need ascending first entries");
        }
        if !ascending(&self.isotherm_table) {
            bail!("{key} isotherm_table needs ascending water activities");
        }
        let [xm, c, k] = self.isotherm_gab;
        if !(pos(xm) && pos(c) && pos(k) && k < 1.0) {
            bail!("{key} isotherm_gab = [X_m, C, K] needs positive values and K < 1");
        }
        if !spray.evaporation.on() {
            bail!(
                "{key} needs [spray.evaporation] model = \"ranz-marshall\" or \"abramzon-sirignano\" \
                 (the transfer of heat and vapour)"
            );
        }
        if spray.evaporation.equilibrium != Equilibrium::Raoult {
            bail!(
                "{key} takes the water activity of the film: leave [spray.evaporation] equilibrium out"
            );
        }
        if !matches!(spray.liquid.saturation, Saturation::Water) {
            bail!("{key}: the film is water, so [spray.liquid] saturation must be \"water\"");
        }
        if spray.breakup.on() {
            bail!("{key}: solid particles do not break up; leave [spray.breakup] out");
        }
        if spray.collision.on() {
            bail!(
                "{key}: the drop collisions do not apply to solid particles; leave [spray.collision] out"
            );
        }
        if spray.steady.is_some() {
            bail!(
                "{key} needs a transient case (the steady spray mode is not available for it yet)"
            );
        }
        Ok(())
    }

    /// The material of the kernel (its tables borrow from `tables`, which
    /// [`WetSolid::tables`] fills).
    pub fn material<'a>(
        &self,
        liquid: &Liquid,
        tables: &'a WetTables,
    ) -> foehncraft_kernels::wet_particle::WetMaterial<'a> {
        use foehncraft_kernels::wet_particle::{Isotherm, WetMaterial, kinetics};
        let base = WetMaterial::sucrose();
        WetMaterial {
            kinetics: match self.kinetics {
                WetKinetics::Film => kinetics::FILM,
                WetKinetics::Cdc => kinetics::CDC,
                WetKinetics::Rea => kinetics::REA,
            },
            rho_core: self.core_density,
            cp_core: self.core_specific_heat,
            rho_water: liquid.density,
            cp_water: liquid.specific_heat,
            rho_dissolved: self.dissolved_density,
            dissolution_heat: self.dissolution_heat,
            cr_rate: self.crystallisation_rate,
            cr_activation: self.crystallisation_activation,
            cr_t_ref: self.crystallisation_temperature,
            cr_order: self.crystallisation_order,
            tg_solid: self.glass_transition,
            gordon_taylor: self.gordon_taylor,
            sticky_dt: self.sticky_temperature_difference,
            sticky_film: self.sticky_film,
            x_critical: self.critical_moisture,
            cdc_curve: &tables.cdc,
            rea_curve: &tables.rea,
            isotherm: if tables.isotherm.is_empty() {
                let [xm, c, k] = self.isotherm_gab;
                Isotherm::Gab { xm, c, k }
            } else {
                Isotherm::Table(&tables.isotherm)
            },
            shrinkage: &tables.shrinkage,
            ..base
        }
    }

    /// The tables in the kernel's form.
    pub fn tables(&self) -> WetTables {
        let t = |p: &[[f64; 2]]| p.iter().map(|q| (q[0], q[1])).collect();
        WetTables {
            cdc: t(&self.cdc_curve),
            rea: t(&self.rea_curve),
            isotherm: t(&self.isotherm_table),
            shrinkage: t(&self.shrinkage_curve),
        }
    }
}

/// The tables of [`WetSolid`] as (x, y) pairs.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct WetTables {
    /// CDC curve.
    pub cdc: Vec<(f64, f64)>,
    /// REA curve.
    pub rea: Vec<(f64, f64)>,
    /// Isotherm points (a_w, X).
    pub isotherm: Vec<(f64, f64)>,
    /// Shrinkage curve (X, D/D₀).
    pub shrinkage: Vec<(f64, f64)>,
}

/// `[spray.ecn]`: the liquid length and the vapour penetration as the ECN
/// modelling standard defines them (ecn.sandia.gov, Modeling Standards,
/// D315). Liquid length: the farthest axial position where the projected
/// liquid volume PLV = ∫ LVF dy across the spray (along the line of sight)
/// falls to a threshold. Vapour penetration: the farthest axial distance
/// from the nozzle where the fuel mass fraction is `vapour_fraction`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Ecn {
    /// PLV thresholds (m, liquid volume per projected area: 2e-7 m is the
    /// ECN 0.2·10⁻³ mm³/mm²); default `[2e-7, 2e-6]`, the two values of the
    /// standard. One liquid length per threshold.
    pub plv: Vec<f64>,
    /// Size of the square bins of the projection (m), along the axis and
    /// across it (default 2.5e-4, the smallest cell the standard
    /// recommends for RANS Lagrangian sprays).
    pub bin: f64,
    /// The line of sight (any direction not along the injector axis; its
    /// part across the axis is used); default: the coordinate axis most
    /// nearly perpendicular to the injector axis.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub line_of_sight: Option<[f64; 3]>,
    /// Fuel mass fraction of the vapour penetration (default 1e-3, the
    /// 0.1 % of the standard); needs evaporation.
    pub vapour_fraction: f64,
}

impl Default for Ecn {
    fn default() -> Self {
        Self {
            plv: vec![2e-7, 2e-6],
            bin: 2.5e-4,
            line_of_sight: None,
            vapour_fraction: 1e-3,
        }
    }
}

/// `[spray.steady]`: the steady spray mode (D260, SP2s). A parcel is a
/// *stream*: it stands for a number of droplets per second, starts at its
/// injector and is followed through the frozen steady gas until it leaves,
/// sticks or reaches `max_time`. With two-way coupling a stream pass runs
/// every `every` outer iterations and the gas takes the sources relaxed
/// between passes, S ← S + α (S_new − S).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Steady {
    /// Streams per injector (default 200). Their directions and sizes are
    /// drawn as those of the parcels of a transient run (keyed by the
    /// stream, D121), so every pass follows the same streams.
    pub streams: u32,
    /// A stream pass every this many outer iterations (default 10).
    pub every: usize,
    /// Relaxation α of the sources between passes (default 0.5; 1: the
    /// sources of the last pass as they are).
    pub relaxation: f64,
    /// The source residual below which the spray counts as converged
    /// (default 1e-3): the difference between the relaxed sources the gas
    /// holds and those of the last pass, over the sources of the last pass
    /// (L1 sums over the spray cells, momentum and heat, the larger).
    pub tolerance: f64,
    /// Longest time a stream is followed (s, default 10); a stream still
    /// in the flow then is counted as unfinished (SPR007).
    pub max_time: f64,
    /// The key of the streams (default 0): another seed draws other
    /// directions, sizes and eddies, for the statistical error of the one
    /// sample (D260 (3)).
    pub seed: u64,
}

impl Default for Steady {
    fn default() -> Self {
        Self {
            streams: 200,
            every: 10,
            relaxation: 0.5,
            tolerance: 1e-3,
            max_time: 10.0,
            seed: 0,
        }
    }
}

/// The turbulent dispersion model of the parcels (D243).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Dispersion {
    /// The parcels see the mean gas velocity.
    #[default]
    None,
    /// Eddy lifetime (Gosman and Ioannides 1983): a parcel sees the mean
    /// gas velocity plus an isotropic Gaussian fluctuation of variance
    /// 2k/3 per component, kept for the eddy interaction time, the shorter
    /// of the eddy lifetime and the time the parcel needs to cross the
    /// eddy.
    EddyLifetime,
    /// Continuous random walk (D243, answered 2026-11-24): follows; refused
    /// in this version.
    RandomWalk,
}

/// Whether the gas feels the parcels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum CouplingMode {
    /// The parcels feel the gas, the gas does not feel them (SP1).
    #[default]
    OneWay,
    /// Momentum exchange in both directions (SP2): the drag on the parcels
    /// is a source of the gas momentum, in value-plus-slope form with the
    /// closing step (D250) and passes inside the time step (D252).
    TwoWay,
}

/// What the parcels give back to the turbulence of the gas (D330).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum TurbulenceCoupling {
    /// Nothing: the turbulence of the gas disperses the parcels (D243), the
    /// parcels do not act on it.
    #[default]
    None,
    /// The work of the gas eddies on the parcels they disperse is taken
    /// from k (Amsden, O'Rourke and Butler 1989, KIVA-II, LA-11560-MS,
    /// Eqs. 7, 8, 46 and C-4): W = −Σ m_p Δv_p·u′_p / (Δt V) per cell, with
    /// Δv_p the drag change of the parcel's velocity in a sub-step and u′_p
    /// the fluctuation of its eddy, of which only the part correlated with
    /// the eddy is booked (the parcel's response to it, [`crate::Eddy::v`]),
    /// never positive; the dissipation (ε) gets c_s (ε/k) W with c_s = 1.5
    /// (the length scale k^{3/2}/ε kept), and ω of SST the same source
    /// written with ε = β* k ω, (c_s − 1)(ω/k) W: the drops take energy
    /// out of the turbulence.
    DispersionWork,
}

/// The number of parcel passes in a time step (D252): a number, or
/// `"converged"` (passes until the coupling lag is below `tolerance`, at
/// most `max_passes`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(untagged)]
pub enum Passes {
    /// A fixed number of passes (at least 1).
    Fixed(u32),
    /// `"converged"`.
    Named(PassesName),
}

/// The named form of [`Passes`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum PassesName {
    /// Passes until the coupling lag is below the tolerance.
    Converged,
}

impl Default for Passes {
    fn default() -> Self {
        Self::Named(PassesName::Converged)
    }
}

/// `[spray.coupling]` (D252, decided by the maintainer 2026-11-24: passes
/// = "converged", max_passes = 3).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Coupling {
    /// `one-way` (default) or `two-way`.
    pub mode: CouplingMode,
    /// Parcel passes per time step: a number, or `"converged"`.
    pub passes: Passes,
    /// The coupling lag below which the passes of a step end (largest
    /// change of the gas velocity of a spray cell between the frozen state
    /// of the pass and the solve, over the larger of the largest slip
    /// velocity of the spray cells and the largest change of their gas
    /// velocity in the step; default 1e-3).
    pub tolerance: f64,
    /// The largest number of passes with `"converged"` (default 3).
    pub max_passes: u32,
    /// A sub-step ends when the particle Reynolds number would change by
    /// more than this fraction of max(Re, 1) (D251; default 0.2).
    pub max_reynolds_change: f64,
    /// What the parcels give back to the turbulence of the gas (D330):
    /// `none` (default) or `dispersion-work`, the work the eddies of the
    /// dispersion do on the drops taken out of k with the matching ε or ω
    /// term of KIVA-II (needs `mode = "two-way"` and `[spray] dispersion =
    /// "eddy-lifetime"`; not in the steady mode). Drops small next to the
    /// eddies only damp the turbulence, strongly in a dense spray.
    pub turbulence: TurbulenceCoupling,
    /// The radius R (m) of the sphere over which the parcels see the gas
    /// and give their momentum, heat and vapour to it (D316, after Torelli
    /// et al. 2014): the cells within R of the parcel's cell, weighted by
    /// their volume in the sphere, in place of the cell alone. Near a
    /// nozzle the exchange then does not follow the cell size. Left out
    /// (default): the parcel's own cell. Needs `mode = "two-way"`; not in
    /// the steady mode.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spreading_radius: Option<f64>,
    /// Whether the liquid takes room from the gas (D316): `neglected`
    /// (default) or `displaces-gas`, the gas fills only the share 1 − α_l
    /// of a cell in its continuity, momentum, energy, species and
    /// turbulence equations, with α_l from the volume of the parcels
    /// (spread over `spreading_radius` when set). Needs `mode = "two-way"`
    /// and `[energy] density = "variable"`; not in the steady mode.
    #[serde(skip_serializing_if = "LiquidVolume::is_neglected")]
    pub liquid_volume: LiquidVolume,
    /// The largest liquid volume fraction the gas equations take with
    /// `liquid_volume = "displaces-gas"` (default 0.6, about the packing of
    /// touching spheres); cells above it are counted.
    #[serde(skip_serializing_if = "is_default_fraction")]
    pub max_liquid_fraction: f64,
}

/// The default of `[spray.coupling] max_liquid_fraction`.
const MAX_LIQUID_FRACTION: f64 = 0.6;

fn is_default_fraction(x: &f64) -> bool {
    *x == MAX_LIQUID_FRACTION
}

/// Whether the liquid of the parcels takes room from the gas (D316).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum LiquidVolume {
    /// The gas fills the whole cell (dilute spray).
    #[default]
    Neglected,
    /// The gas fills the share the liquid leaves.
    DisplacesGas,
}

impl LiquidVolume {
    fn is_neglected(&self) -> bool {
        *self == LiquidVolume::Neglected
    }
}

impl Default for Coupling {
    fn default() -> Self {
        Self {
            mode: CouplingMode::OneWay,
            passes: Passes::default(),
            tolerance: 1e-3,
            max_passes: 3,
            max_reynolds_change: 0.2,
            turbulence: TurbulenceCoupling::None,
            spreading_radius: None,
            liquid_volume: LiquidVolume::Neglected,
            max_liquid_fraction: MAX_LIQUID_FRACTION,
        }
    }
}

impl Coupling {
    /// True with two-way coupling.
    pub fn two_way(&self) -> bool {
        self.mode == CouplingMode::TwoWay
    }

    /// True when the liquid takes room from the gas (D316), as asked for by
    /// `liquid_volume` ([`SpraySection::displaces_gas`] has the dense flow
    /// as well).
    fn displaces_gas(&self) -> bool {
        self.liquid_volume == LiquidVolume::DisplacesGas
    }

    /// The largest number of passes of a step, and whether they end on the
    /// coupling lag.
    pub fn pass_limit(&self) -> (u32, bool) {
        match self.passes {
            Passes::Fixed(n) => (n, false),
            Passes::Named(PassesName::Converged) => (self.max_passes, true),
        }
    }
}

/// Who follows the parcels through a time step (`[spray] tracker`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Tracker {
    /// The host tracker.
    #[default]
    Host,
    /// The single-source kernel on the flow device (GPU plan G8), for the
    /// sprays it covers; the others keep the host tracker. The same numbers,
    /// bit for bit. Slower than the host tracker where measured (an RTX 2080
    /// took up to 18 times as long for a run with evaporating drops).
    Kernel,
}

impl Tracker {
    fn is_host(&self) -> bool {
        *self == Tracker::Host
    }
}

/// How the liquid penetration is measured (D265).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Penetration {
    /// Distance along the injector axis.
    #[default]
    Axial,
    /// Straight distance from the injector position.
    Radial,
}

/// The file of `include`: the injectors and the liquid.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct SprayFile {
    liquid: Option<Liquid>,
    #[serde(rename = "injector")]
    injectors: Vec<Injector>,
    #[serde(rename = "device")]
    devices: Vec<crate::device::Device>,
}

impl Default for SpraySection {
    fn default() -> Self {
        Self {
            include: None,
            liquid: Liquid::default(),
            injectors: Vec::new(),
            devices: Vec::new(),
            surfaces_in_metres: false,
            device_warnings: Vec::new(),
            wall_mode: BoundaryMode::Stick,
            restitution_normal: 1.0,
            restitution_tangential: 1.0,
            boundary: BTreeMap::new(),
            max_courant: 0.5,
            max_substeps: 100_000,
            tracker: Tracker::Host,
            write_every: 0,
            penetration_fraction: 0.95,
            penetration: Penetration::Axial,
            coupling: Coupling::default(),
            dispersion: Dispersion::None,
            steady: None,
            evaporation: Evaporation::default(),
            breakup: Breakup::default(),
            collision: Collision::default(),
            ecn: None,
            wet_solid: None,
            dense: None,
            fills: Vec::new(),
        }
    }
}

impl SpraySection {
    /// True when the parcels take room from the gas: `[spray.coupling]
    /// liquid_volume = "displaces-gas"` (D316) or a dense flow.
    pub fn displaces_gas(&self) -> bool {
        self.dense.is_some() || self.coupling.displaces_gas()
    }

    /// The largest share of a cell the gas equations give the parcels.
    pub fn max_displaced(&self) -> f64 {
        let m = self.coupling.max_liquid_fraction;
        // (a bed may pass close packing by a little between two steps)
        self.dense
            .as_ref()
            .map_or(m, |d| m.max(d.close_packing + 0.05))
    }

    /// True when the case has no spray.
    pub fn is_empty(&self) -> bool {
        self.include.is_none() && self.injectors.is_empty() && self.fills.is_empty()
    }

    /// Resolves the include path against the case directory.
    pub fn resolve_paths(&mut self, dir: &Path) {
        if let Some(f) = &mut self.include {
            *f = dir.join(&*f);
        }
        for i in &mut self.injectors {
            for f in [&mut i.samples, &mut i.nozzle_file].into_iter().flatten() {
                *f = dir.join(&*f);
            }
        }
        for d in &mut self.devices {
            if let Some(f) = &mut d.file {
                *f = dir.join(&*f);
            }
        }
    }

    /// The section of an injector file alone (the file of `include`:
    /// `[liquid]`, `[[injector]]`, `[[device]]`), loaded and checked as in
    /// a case; for the tool `spray.devices`.
    pub fn from_file(path: &Path) -> Result<Self> {
        let mut s = Self {
            include: Some(path.to_path_buf()),
            ..Self::default()
        };
        s.load()?;
        Ok(s)
    }

    /// Reads the include file into the section (D246) and checks the values.
    pub fn load(&mut self) -> Result<()> {
        if let Some(path) = self.include.take() {
            let text = std::fs::read_to_string(&path)
                .map_err(|e| anyhow::anyhow!("spray file {}: {e}", path.display()))?;
            let f: SprayFile = toml::from_str(&text)
                .map_err(|e| anyhow::anyhow!("spray file {}: {e}", path.display()))?;
            if !f.injectors.is_empty() && !self.injectors.is_empty() {
                bail!(
                    "[spray] injector is defined in the case and in {} (a key defined twice is an error, D114)",
                    path.display()
                );
            }
            if !f.devices.is_empty() && !self.devices.is_empty() {
                bail!(
                    "[spray] device is defined in the case and in {} (a key defined twice is an error, D114)",
                    path.display()
                );
            }
            // the STL of a device lies next to the file that names it (D343)
            let fdir = path.parent().unwrap_or(Path::new("")).to_path_buf();
            let metres = self.surfaces_in_metres;
            self.devices.extend(f.devices.into_iter().map(|mut d| {
                if metres && d.geometry == crate::device::Geometry::Stl {
                    d.scale = d.scale.or(Some(1.0));
                }
                if let Some(p) = &mut d.file {
                    *p = fdir.join(&*p);
                }
                d
            }));
            if f.liquid.is_some() && self.liquid != Liquid::default() {
                bail!(
                    "[spray.liquid] is defined in the case and in {} (a key defined twice is an error, D114)",
                    path.display()
                );
            }
            if let Some(l) = f.liquid {
                self.liquid = l;
            }
            // the sample tables (D322) and nozzle files (CV4) of the spray
            // file lie next to it
            let dir = path.parent().unwrap_or(Path::new(""));
            self.injectors.extend(f.injectors.into_iter().map(|mut i| {
                for f in [&mut i.samples, &mut i.nozzle_file].into_iter().flatten() {
                    *f = dir.join(&*f);
                }
                i
            }));
        }
        self.place_devices()?;
        for i in &mut self.injectors {
            if let Some(p) = &i.samples {
                let data = Samples::read(p)
                    .map_err(|e| anyhow::anyhow!("[[spray.injector]] {}: {e:#}", i.name))?;
                i.sample_data = Some(std::sync::Arc::new(data));
            }
            i.apply_nozzle()
                .map_err(|e| anyhow::anyhow!("[[spray.injector]] {}: {e:#}", i.name))?;
        }
        self.liquid.apply_library()?;
        self.validate()
    }

    /// The injectors that name a device hole (D342): `hole = "all"`
    /// expanded, `position` and `direction` computed where left out, and the
    /// ones given checked against the hole. Injectors without `device` are
    /// left as they are.
    fn place_devices(&mut self) -> Result<()> {
        let mut placed = BTreeMap::new();
        for d in &self.devices {
            if placed.contains_key(&d.name) {
                bail!("[[spray.device]] {}: the name is used twice", d.name);
            }
            placed.insert(d.name.clone(), (d.frame()?, d.placed_holes()?));
            match (d.geometry, &d.file) {
                (crate::device::Geometry::Stl, None) => {
                    bail!("[[spray.device]] {}: geometry = \"stl\" needs file", d.name)
                }
                (crate::device::Geometry::Stl, Some(p)) if !p.is_file() => {
                    bail!(
                        "[[spray.device]] {}: file {} not found",
                        d.name,
                        p.display()
                    )
                }
                (g, Some(_)) if g != crate::device::Geometry::Stl => {
                    bail!("[[spray.device]] {}: file needs geometry = \"stl\"", d.name)
                }
                _ => {}
            }
            if d.scale.is_some_and(|s| !(s.is_finite() && s > 0.0)) {
                bail!(
                    "[[spray.device]] {}: scale must be positive and finite",
                    d.name
                );
            }
            if let Some(g) = d.glyph_length
                && !(g.is_finite() && g > 0.0)
            {
                bail!(
                    "[[spray.device]] {}: glyph_length must be positive (m)",
                    d.name
                );
            }
        }
        self.device_warnings.clear();
        let mut out = Vec::with_capacity(self.injectors.len());
        for inj in std::mem::take(&mut self.injectors) {
            let n = inj.name.clone();
            let given_pos = inj.position.iter().all(|x| !x.is_nan());
            let given_dir = inj.direction.iter().all(|x| !x.is_nan());
            let Some(dn) = inj.device.clone() else {
                if inj.hole.is_some() || inj.offset.is_some() {
                    bail!("[[spray.injector]] {n}: hole and offset need device (D342)");
                }
                if !given_pos {
                    bail!(
                        "[[spray.injector]] {n}: position is required (or give device and hole, D342)"
                    );
                }
                if !given_dir {
                    bail!(
                        "[[spray.injector]] {n}: direction is required (or give device and hole, D342)"
                    );
                }
                out.push(inj);
                continue;
            };
            let Some((frame, holes)) = placed.get(&dn) else {
                bail!("[[spray.injector]] {n}: device {dn} is not a [[spray.device]]");
            };
            let Some(hn) = inj.hole.clone() else {
                bail!("[[spray.injector]] {n}: device needs hole (a hole name or \"all\")");
            };
            if let Some(o) = inj.offset
                && !o.iter().all(|x| x.is_finite())
            {
                bail!("[[spray.injector]] {n}: offset must be finite");
            }
            let chosen: Vec<&crate::device::PlacedHole> = if hn == "all" {
                if given_pos || given_dir {
                    bail!(
                        "[[spray.injector]] {n}: hole = \"all\" computes position and direction; leave them out"
                    );
                }
                holes.iter().collect()
            } else {
                match holes.iter().find(|h| h.name == hn) {
                    Some(h) => vec![h],
                    None => bail!("[[spray.injector]] {n}: device {dn} has no hole {hn}"),
                }
            };
            for h in chosen {
                let mut i = inj.clone();
                let off = inj.offset.unwrap_or([0.0; 3]);
                if hn == "all" {
                    i.name = format!("{n}/{}", h.name);
                    i.hole = Some(h.name.clone());
                }
                let want = [h.exit[0] + off[0], h.exit[1] + off[1], h.exit[2] + off[2]];
                if given_pos && given_dir {
                    let r = crate::device::exit_radius(frame, h);
                    if let Some(m) = crate::device::mismatch(h, r, off, inj.position, inj.direction)
                    {
                        self.device_warnings.push(format!(
                            "[[spray.injector]] {n}: {m} of device {dn}; the injector's own \
                             position and direction are used"
                        ));
                    }
                }
                if !given_pos {
                    i.position = want;
                }
                if !given_dir {
                    i.direction = h.direction;
                }
                out.push(i);
            }
        }
        self.injectors = out;
        // the surface check of a user STL (D343 with D225): reported, not
        // repaired; an open surface is fine for a picture (D344)
        for d in &self.devices {
            if d.geometry != crate::device::Geometry::Stl {
                continue;
            }
            let t = d.surface()?;
            let r = foehncraft_mesh::surface::check(&foehncraft_mesh::surface::Surface::new(&t));
            let mut bad = Vec::new();
            if r.flipped_edges > 0 {
                bad.push(format!(
                    "{} edges between triangles of opposite orientation",
                    r.flipped_edges
                ));
            }
            if r.n_degenerate > 0 {
                bad.push(format!("{} degenerate triangles", r.n_degenerate));
            }
            if r.n_duplicates > 0 {
                bad.push(format!("{} duplicate triangles", r.n_duplicates));
            }
            if !bad.is_empty() {
                self.device_warnings.push(format!(
                    "[[spray.device]] {}: the surface has {} (drawn as it is, not repaired)",
                    d.name,
                    bad.join(", ")
                ));
            }
        }
        Ok(())
    }

    /// The nozzle keys of the KH-ACT breakup of injector `i` named `n`
    /// (D307).
    fn validate_nozzle(&self, i: &Injector, n: &str) -> Result<()> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        for (k, v) in [
            ("hole_length", i.hole_length),
            ("nozzle_k", i.nozzle_k),
            ("nozzle_epsilon", i.nozzle_epsilon),
        ] {
            if let Some(v) = v
                && !pos(v)
            {
                bail!("[[spray.injector]] {n}: {k} must be positive and finite");
            }
        }
        if let Some(cd) = i.discharge_coefficient
            && !(cd > 0.0 && cd <= i.area_contraction)
        {
            bail!(
                "[[spray.injector]] {n}: discharge_coefficient must be in (0, area_contraction] \
                 (C_d = C_a C_v with C_v at most 1; area_contraction is {})",
                i.area_contraction
            );
        }
        if !(i.inlet_loss.is_finite() && i.inlet_loss >= 0.0) {
            bail!("[[spray.injector]] {n}: inlet_loss must be zero or positive");
        }
        if i.nozzle_k.is_some() != i.nozzle_epsilon.is_some() {
            bail!("[[spray.injector]] {n}: give nozzle_k and nozzle_epsilon together");
        }
        let given = i.nozzle_k.is_some();
        let estimate = i.hole_length.is_some() || i.discharge_coefficient.is_some();
        if given && estimate {
            bail!(
                "[[spray.injector]] {n}: give either nozzle_k and nozzle_epsilon or \
                 hole_length and discharge_coefficient, not both"
            );
        }
        if estimate && (i.hole_length.is_none() || i.discharge_coefficient.is_none()) {
            bail!(
                "[[spray.injector]] {n}: the nozzle turbulence estimate needs both hole_length \
                 and discharge_coefficient"
            );
        }
        if (given || estimate) && i.hole_diameter.is_none() {
            bail!("[[spray.injector]] {n}: the nozzle turbulence needs hole_diameter");
        }
        // the nozzle describes the hole, whatever the model: kh-rt leaves
        // its turbulence unused
        if !self.breakup.act() {
            return Ok(());
        }
        if i.hole_diameter.is_some() && !given && !estimate {
            bail!(
                "[[spray.injector]] {n}: kh-act needs the turbulence of the liquid at the hole \
                 exit: hole_length and discharge_coefficient (the estimate of Huh and Gosman), \
                 or nozzle_k and nozzle_epsilon"
            );
        }
        if let (Some(cd), true) = (i.discharge_coefficient, estimate)
            && 1.0 / (cd * cd) - i.inlet_loss - 1.0 <= 0.0
        {
            bail!(
                "[[spray.injector]] {n}: with discharge_coefficient {cd} and inlet_loss {} the \
                 losses leave no wall friction for the nozzle turbulence estimate \
                 (1/C_d² − K_c − 1 must be positive); give nozzle_k and nozzle_epsilon",
                i.inlet_loss
            );
        }
        Ok(())
    }

    /// Checks the values.
    pub fn validate(&self) -> Result<()> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if let Some(w) = &self.wet_solid {
            w.validate(self)?;
        }
        if self.dispersion == Dispersion::RandomWalk {
            bail!(
                "[spray] dispersion = \"random-walk\" is not available in this version; use \"eddy-lifetime\""
            );
        }
        if matches!(self.liquid.saturation, Saturation::Library) && self.liquid.data().is_none() {
            bail!("[spray.liquid] saturation = \"library\" needs a library liquid (`library`)");
        }
        if !pos(self.liquid.density) {
            bail!("[spray.liquid] density must be positive and finite");
        }
        if !pos(self.liquid.specific_heat) {
            bail!("[spray.liquid] specific_heat must be positive and finite");
        }
        if !pos(self.liquid.temperature) {
            bail!("[spray.liquid] temperature must be positive and finite (K)");
        }
        if !pos(self.liquid.latent_heat) {
            bail!("[spray.liquid] latent_heat must be positive and finite (J/kg)");
        }
        if !pos(self.liquid.latent_heat_temperature) {
            bail!("[spray.liquid] latent_heat_temperature must be positive and finite (K)");
        }
        let ev = &self.evaporation;
        if !(ev.max_mass_change > 0.0 && ev.max_mass_change < 1.0) {
            bail!("[spray.evaporation] max_mass_change must be in (0, 1)");
        }
        if !pos(ev.max_temperature_change) {
            bail!("[spray.evaporation] max_temperature_change must be positive (K)");
        }
        if !(ev.min_diameter.is_finite() && ev.min_diameter >= 0.0) {
            bail!("[spray.evaporation] min_diameter must be zero or positive (m)");
        }
        if ev.on() && self.liquid.vapour.is_none() {
            bail!(
                "[spray.evaporation] needs the species the liquid evaporates into: \
                 [spray.liquid] vapour = \"H2O\" (a species of [species])"
            );
        }
        let br = &self.breakup;
        for (k, v) in [
            ("b0", br.b0),
            ("b1", br.b1),
            ("c_rt", br.c_rt),
            ("c_tau", br.c_tau),
            ("c_tcav", br.c_tcav),
        ] {
            if !pos(v) {
                bail!("[spray.breakup] {k} must be positive and finite");
            }
        }
        if let Some(c) = br.breakup_length
            && !(c.is_finite() && c >= 0.0)
        {
            bail!("[spray.breakup] breakup_length must be zero or positive");
        }
        if !(br.shed_fraction >= 1e-4 && br.shed_fraction < 1.0) {
            bail!("[spray.breakup] shed_fraction must be in [1e-4, 1)");
        }
        if self.collision.on() {
            if !self.liquid.surface_tension.is_some_and(pos) {
                bail!(
                    "[spray.collision] needs the surface tension of the liquid (the collision \
                     Weber number): [spray.liquid] surface_tension = 0.02 (N/m, positive)"
                );
            }
            if let Some(h) = self.collision.cell
                && !(h.is_finite() && h > 0.0)
            {
                bail!("[spray.collision] cell must be a positive length (m), got {h}");
            }
            if self.steady.is_some() {
                bail!(
                    "[spray.collision] needs the transient spray: the streams of [spray.steady] \
                     carry rates, not drops that meet; run the case transient"
                );
            }
        }
        if br.needs_properties() {
            let what = if br.on() {
                "the breakup"
            } else if br.corrected() {
                "the Corrected Distortion drag"
            } else {
                "the dynamic drag"
            };
            if !self.liquid.surface_tension.is_some_and(pos) {
                bail!(
                    "[spray.breakup] {what} needs the surface tension of the liquid: \
                     [spray.liquid] surface_tension = 0.02 (N/m, positive)"
                );
            }
            if !self.liquid.viscosity.is_some_and(pos) {
                bail!(
                    "[spray.breakup] {what} needs the viscosity of the liquid: \
                     [spray.liquid] viscosity = 1e-3 (Pa s, positive)"
                );
            }
            if self.steady.is_some() {
                bail!(
                    "[spray.breakup] is not available in the steady spray mode in this version \
                     (a stream cannot shed child streams yet); run the case transient"
                );
            }
        }
        for (k, v) in [
            ("surface_tension", self.liquid.surface_tension),
            ("viscosity", self.liquid.viscosity),
            ("vapour_pressure", self.liquid.vapour_pressure),
        ] {
            if let Some(v) = v
                && !pos(v)
            {
                bail!("[spray.liquid] {k} must be positive and finite");
            }
        }
        for inj in &self.injectors {
            if let Some(t) = inj.temperature
                && !pos(t)
            {
                bail!(
                    "[[injector]] `{}`: temperature must be positive and finite (K)",
                    inj.name
                );
            }
        }
        for (k, v) in [
            ("restitution_normal", self.restitution_normal),
            ("restitution_tangential", self.restitution_tangential),
        ] {
            if !(0.0..=1.0).contains(&v) {
                bail!("[spray] {k} must be between 0 and 1");
            }
        }
        if !pos(self.max_courant) {
            bail!("[spray] max_courant must be positive");
        }
        if !(self.penetration_fraction > 0.0 && self.penetration_fraction <= 1.0) {
            bail!("[spray] penetration_fraction must be in (0, 1]");
        }
        if let Some(e) = &self.ecn {
            if self.steady.is_some() {
                bail!(
                    "[spray.ecn] needs the transient spray: the streams of [spray.steady] carry \
                     rates, not the liquid in the flow"
                );
            }
            if e.plv.iter().any(|&v| !pos(v)) {
                bail!("[spray.ecn] plv thresholds must be positive (m, 2e-7 = 0.2e-3 mm3/mm2)");
            }
            if !pos(e.bin) {
                bail!("[spray.ecn] bin must be positive (m)");
            }
            if !(e.vapour_fraction > 0.0 && e.vapour_fraction < 1.0) {
                bail!("[spray.ecn] vapour_fraction must be in (0, 1)");
            }
            if let Some(l) = e.line_of_sight {
                for inj in &self.injectors {
                    let a = inj.direction;
                    let na = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                    let nl = (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt();
                    let c = (a[0] * l[0] + a[1] * l[1] + a[2] * l[2]) / (na * nl);
                    if !(nl > 0.0 && c.abs() < 0.99) {
                        bail!(
                            "[spray.ecn] line_of_sight must not lie along the axis of injector `{}`",
                            inj.name
                        );
                    }
                }
            }
        }
        let c = &self.coupling;
        if let Passes::Fixed(0) = c.passes {
            bail!("[spray.coupling] passes must be at least 1");
        }
        if c.max_passes == 0 {
            bail!("[spray.coupling] max_passes must be at least 1");
        }
        if !pos(c.tolerance) {
            bail!("[spray.coupling] tolerance must be positive");
        }
        if !pos(c.max_reynolds_change) {
            bail!("[spray.coupling] max_reynolds_change must be positive");
        }
        if c.turbulence == TurbulenceCoupling::DispersionWork {
            if !c.two_way() {
                bail!(
                    "[spray.coupling] turbulence = \"dispersion-work\" needs mode = \"two-way\": \
                     the work goes to the gas only when the gas feels the parcels"
                );
            }
            if self.dispersion != Dispersion::EddyLifetime {
                bail!(
                    "[spray.coupling] turbulence = \"dispersion-work\" needs [spray] dispersion = \
                     \"eddy-lifetime\": the work is that of the eddies the parcels see"
                );
            }
            if self.steady.is_some() {
                bail!(
                    "[spray.coupling] turbulence = \"dispersion-work\" is not available in the \
                     steady spray mode yet ([spray.steady]); run the case in time"
                );
            }
        }
        if let Some(r) = c.spreading_radius {
            if !pos(r) {
                bail!("[spray.coupling] spreading_radius must be a positive length (m), got {r}");
            }
            if !c.two_way() {
                bail!(
                    "[spray.coupling] spreading_radius needs mode = \"two-way\": it spreads what \
                     the parcels give the gas"
                );
            }
        }
        if c.displaces_gas() && !c.two_way() {
            bail!(
                "[spray.coupling] liquid_volume = \"displaces-gas\" needs mode = \"two-way\": \
                 the gas must feel the parcels"
            );
        }
        if !(c.max_liquid_fraction > 0.0 && c.max_liquid_fraction < 1.0) {
            bail!("[spray.coupling] max_liquid_fraction must lie between 0 and 1");
        }
        if self.steady.is_some() && (c.spreading_radius.is_some() || c.displaces_gas()) {
            bail!(
                "[spray.coupling] spreading_radius and liquid_volume are not available in the \
                 steady spray mode ([spray.steady]); run the case in time"
            );
        }
        if let Some(d) = &self.dense {
            if !(d.close_packing > 0.1 && d.close_packing < 0.75) {
                bail!("[spray.dense] close_packing must lie between 0.1 and 0.75");
            }
            if !pos(d.stress_constant) {
                bail!("[spray.dense] stress_constant must be positive (Pa)");
            }
            if !(1.0..=10.0).contains(&d.stress_exponent) {
                bail!("[spray.dense] stress_exponent must lie between 1 and 10");
            }
            if !(d.restitution > 0.0 && d.restitution <= 1.0) {
                bail!("[spray.dense] restitution must lie in (0, 1]");
            }
            if c.spreading_radius.is_some() {
                bail!(
                    "[spray.dense] shares the exchange by the place of the parcels: leave out \
                     [spray.coupling] spreading_radius"
                );
            }
            if self.steady.is_some() {
                bail!("[spray.dense] needs a case in time, not the steady spray mode");
            }
            if self.breakup.needs_properties() || self.collision.on() {
                bail!(
                    "[spray.dense] is for solid particles: leave out [spray.breakup] and \
                     [spray.collision]"
                );
            }
            if !self.coupling.two_way() {
                bail!(
                    "[spray.dense] needs [spray.coupling] mode = \"two-way\": the gas of a \
                     dense flow feels the particles"
                );
            }
        }
        for (k, f) in self.fills.iter().enumerate() {
            let what = format!("[[spray.fill]] {}", k + 1);
            if !(0..3).all(|i| f.upper[i] > f.lower[i]) {
                bail!("{what}: upper must lie above lower in every direction");
            }
            let most = self.dense.as_ref().map_or(0.75, |d| d.close_packing);
            if !(f.solid_fraction > 0.0 && f.solid_fraction < most) {
                bail!("{what}: solid_fraction must lie between 0 and the close packing {most}");
            }
            if f.parcels_per_cell == 0 {
                bail!("{what}: parcels_per_cell must be at least 1");
            }
            match &f.size {
                Some(s) => s
                    .validate()
                    .map_err(|e| anyhow::anyhow!("{what}: size: {e}"))?,
                None if !pos(f.diameter) => {
                    bail!("{what}: give a positive diameter (m) or a size distribution")
                }
                None => {}
            }
            if f.temperature.is_some_and(|t| !pos(t)) {
                bail!("{what}: temperature must be positive (K)");
            }
            if f.moisture.is_some() && self.wet_solid.is_none() {
                bail!("{what}: moisture needs [spray.wet_solid]");
            }
            if f.moisture.is_some_and(|x| !(0.0..0.5).contains(&x)) {
                bail!("{what}: moisture (wet basis) must lie in [0, 0.5)");
            }
            if self.steady.is_some() {
                bail!("{what}: a bed at the start needs a case in time");
            }
        }
        if self.max_substeps == 0 {
            bail!("[spray] max_substeps must be at least 1");
        }
        if let Some(st) = &self.steady {
            if st.streams == 0 {
                bail!("[spray.steady] streams must be at least 1");
            }
            if st.every == 0 {
                bail!("[spray.steady] every must be at least 1");
            }
            if !(st.relaxation > 0.0 && st.relaxation <= 1.0) {
                bail!("[spray.steady] relaxation must be in (0, 1]");
            }
            if !pos(st.tolerance) {
                bail!("[spray.steady] tolerance must be positive");
            }
            if !pos(st.max_time) {
                bail!("[spray.steady] max_time must be positive and finite (s)");
            }
        }
        let mut names = std::collections::BTreeSet::new();
        for i in &self.injectors {
            let n = &i.name;
            if !names.insert(n.clone()) {
                bail!("[[spray.injector]] {n}: the name is used twice");
            }
            let dir2: f64 = i.direction.iter().map(|x| x * x).sum();
            if !(dir2.is_finite() && dir2 > 0.0) {
                bail!("[[spray.injector]] {n}: direction must not be zero");
            }
            if !i.position.iter().all(|x| x.is_finite()) {
                bail!("[[spray.injector]] {n}: position must be finite");
            }
            if !(i.speed.is_finite() && i.speed >= 0.0) {
                bail!("[[spray.injector]] {n}: speed must be zero or positive");
            }
            if let Some(h) = i.hole_diameter
                && !pos(h)
            {
                bail!("[[spray.injector]] {n}: hole_diameter must be positive and finite (m)");
            }
            if !(i.area_contraction > 0.0 && i.area_contraction <= 1.0) {
                bail!("[[spray.injector]] {n}: area_contraction must be in (0, 1]");
            }
            if !(i.flow_share > 0.0 && i.flow_share <= 1.0) {
                bail!("[[spray.injector]] {n}: flow_share must be in (0, 1]");
            }
            if i.area_contraction != 1.0 && i.hole_diameter.is_none() {
                bail!("[[spray.injector]] {n}: area_contraction needs hole_diameter");
            }
            self.validate_nozzle(i, n)?;
            if !i.rate.is_empty() {
                if i.mass_flow != 0.0 {
                    bail!("[[spray.injector]] {n}: give either mass_flow or rate, not both");
                }
                if i.rate.len() < 2 {
                    bail!("[[spray.injector]] {n}: rate needs at least two points [t, kg/s]");
                }
                for w in i.rate.windows(2) {
                    if w[1][0] < w[0][0] {
                        bail!("[[spray.injector]] {n}: the times of rate must not decrease");
                    }
                }
                if i.rate
                    .iter()
                    .any(|r| !(r[0].is_finite() && r[1].is_finite() && r[1] >= 0.0))
                {
                    bail!(
                        "[[spray.injector]] {n}: rate holds finite times and mass flows of zero or more"
                    );
                }
                if i.rate[0][0] < 0.0 {
                    bail!(
                        "[[spray.injector]] {n}: the times of rate start at zero or later (s from start)"
                    );
                }
                let total = i.mass_between(i.rate[0][0], i.rate[i.rate.len() - 1][0]);
                if total.is_nan() || total <= 0.0 {
                    bail!("[[spray.injector]] {n}: rate injects no liquid");
                }
            }

            if !(0.0..180.0).contains(&i.half_angle) {
                bail!("[[spray.injector]] {n}: half_angle must be in [0, 180) degrees");
            }
            if !(i.sector > 0.0 && i.sector <= 360.0) {
                bail!("[[spray.injector]] {n}: sector must be in (0, 360] degrees");
            }
            if i.samples.is_some() {
                for (k, given) in [
                    ("speed", i.speed != 0.0),
                    ("half_angle", i.half_angle != 0.0),
                    ("diameter", i.diameter != 0.0),
                    ("size", i.size.is_some()),
                    ("hole_diameter", i.hole_diameter.is_some()),
                ] {
                    if given {
                        bail!(
                            "[[spray.injector]] {n}: samples gives the sizes and velocities of \
                             the droplets (D322); leave out {k}"
                        );
                    }
                }
                if (i.flow_share - i.sector / 360.0).abs() > 1e-9 {
                    bail!(
                        "[[spray.injector]] {n}: a sector of {} degrees carries the share {} of \
                         the liquid: set flow_share = {} (D322)",
                        i.sector,
                        i.sector / 360.0,
                        i.sector / 360.0
                    );
                }
            } else if i.sector != 360.0 {
                bail!("[[spray.injector]] {n}: sector needs samples (D322)");
            }
            match &i.size {
                _ if i.samples.is_some() => {}
                Some(sz) => {
                    if i.diameter != 0.0 {
                        bail!("[[spray.injector]] {n}: give either diameter or size, not both");
                    }
                    sz.validate()
                        .map_err(|e| anyhow::anyhow!("[[spray.injector]] {n}: size: {e}"))?;
                }
                None => {
                    if !pos(i.diameter) && i.hole_diameter.is_none() {
                        bail!(
                            "[[spray.injector]] {n}: diameter must be positive and finite (or give a size distribution, or hole_diameter for blobs)"
                        );
                    }
                }
            }
            if i.rate.is_empty() && !pos(i.mass_flow) {
                bail!(
                    "[[spray.injector]] {n}: mass_flow must be positive and finite (or give rate)"
                );
            }
            if !i.rate.is_empty() && self.steady.is_some() {
                bail!(
                    "[[spray.injector]] {n}: rate is a transient injection; the steady mode takes mass_flow"
                );
            }
            // zero: a steady case (streams instead of parcels); a
            // transient case needs it (checked with the case)
            if !(i.parcels_per_second.is_finite() && i.parcels_per_second >= 0.0) {
                bail!("[[spray.injector]] {n}: parcels_per_second must be zero or positive");
            }
            if !i.start.is_finite() || i.start < 0.0 {
                bail!("[[spray.injector]] {n}: start must be zero or positive");
            }
            if let Some(e) = i.end
                && !(e.is_finite() && e > i.start)
            {
                bail!("[[spray.injector]] {n}: end must be after start");
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod library_tests {
    use super::*;

    #[test]
    fn a_library_liquid_takes_its_properties_and_checks_its_keys() {
        let mut l = Liquid {
            library: Some("n-heptane".into()),
            temperature: 300.0,
            vapour: Some("NC7H16".into()),
            ..Liquid::default()
        };
        l.apply_library().unwrap();
        let d = &foehncraft_kernels::liquids::N_HEPTANE;
        assert_eq!(l.density, d.density(300.0));
        assert_eq!(l.saturation, Saturation::Library);
        assert_eq!(l.name, "n-heptane");
        assert_eq!(l.surface_tension, Some(d.surface_tension(300.0)));
        assert_eq!(l.viscosity, Some(d.viscosity(300.0)));
        assert_eq!(l.vapour_pressure, Some(d.saturation_pressure(300.0)));
        // applying twice (a re-read of the case) keeps the values
        let once = l.clone();
        l.apply_library().unwrap();
        assert_eq!(l, once);
        // water keeps its IAPWS-95 vapour pressure
        let mut w = Liquid {
            library: Some("water".into()),
            ..Liquid::default()
        };
        w.apply_library().unwrap();
        assert_eq!(w.saturation, Saturation::Water);
        w.apply_library().unwrap();
        // refused: an unknown liquid (the names are listed), a value given
        // beside the library, a property temperature without a library
        let e = Liquid {
            library: Some("benzene".into()),
            ..Liquid::default()
        }
        .apply_library()
        .unwrap_err()
        .to_string();
        assert!(e.contains("iso-octane") && e.contains("n-dodecane"), "{e}");
        let e = Liquid {
            library: Some("n-heptane".into()),
            density: 700.0,
            ..Liquid::default()
        }
        .apply_library()
        .unwrap_err()
        .to_string();
        assert!(e.contains("density"), "{e}");
        assert!(
            Liquid {
                property_temperature: Some(320.0),
                ..Liquid::default()
            }
            .apply_library()
            .is_err()
        );
    }
}
