//! The hand-over file from a nozzle run to a spray (step 36, stage CV4,
//! D475): a flow run through the hole of an injector writes `nozzle.json`
//! with the flow coefficients at the exit of each hole, and an injector of
//! a spray case reads them (`nozzle_file`, `nozzle_name`). The coupling is
//! one way: the spray never acts on the nozzle.
//!
//! **Coefficients.** With the mass flow ṁ and the momentum flux M through
//! the exit area A, the pressure drop Δp from the total pressure upstream
//! to the chamber and the liquid's density ρ_l:
//!
//! - Bernoulli speed U_B = √(2 Δp/ρ_l);
//! - discharge coefficient C_d = ṁ/(A ρ_l U_B);
//! - exit velocity U = M/ṁ and velocity coefficient C_v = U/U_B;
//! - effective area A_eff = ṁ²/(ρ_l M) and area contraction C_a = A_eff/A,
//!   so C_d = C_a C_v (the definitions of the momentum-flux measurements of
//!   diesel nozzles, Payri, Garcia, Salvador and Gimeno 2005, Fuel 84,
//!   551-561). C_a ≤ 1 by the inequality of Cauchy and Schwarz.
//!
//! A parcel of the spray leaves at ṁ/(ρ_l C_a A) = M/ṁ (D306), so the spray
//! starts with the mass and the momentum flux of the nozzle run.

use anyhow::{Result, bail};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::Path;

/// The format name in `nozzle.json`.
pub const FORMAT: &str = "foehncraft.nozzle";
/// The version this crate writes and reads.
pub const VERSION: u32 = 1;

/// The file `nozzle.json`: the holes of a nozzle run.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct NozzleFile {
    /// `foehncraft.nozzle`.
    pub format: String,
    /// The version of the format (1). Readers ignore keys they do not know.
    pub version: u32,
    /// The case that wrote it.
    #[serde(default)]
    pub case: String,
    /// The holes.
    pub nozzles: Vec<NozzleRecord>,
}

/// One hole: the means over the averaging time of the run.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct NozzleRecord {
    /// Name of the hole.
    pub name: String,
    /// Area A of the whole hole at its exit (m²).
    pub area: f64,
    /// Its diameter √(4 A/π) (m).
    pub hole_diameter: f64,
    /// Density of the liquid (kg/m³).
    pub liquid_density: f64,
    /// Mass flow ṁ of the whole hole (kg/s), liquid and vapour.
    pub mass_flow: f64,
    /// Momentum flux M of the whole hole (N).
    pub momentum_flux: f64,
    /// Total pressure upstream (Pa).
    pub upstream_pressure: f64,
    /// Static pressure downstream (Pa).
    pub downstream_pressure: f64,
    /// C_d = ṁ/(A ρ_l U_B).
    pub discharge_coefficient: f64,
    /// C_v = U/U_B.
    pub velocity_coefficient: f64,
    /// C_a = ṁ²/(ρ_l M A).
    pub area_contraction: f64,
    /// Exit velocity U = M/ṁ (m/s).
    pub exit_velocity: f64,
    /// Area mean of the vapour (gas) fraction at the exit.
    pub vapour_fraction: f64,
    /// Turbulent kinetic energy of the liquid at the exit (m²/s², mean
    /// weighted with the liquid's flux; with a turbulence model).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k: Option<f64>,
    /// Its dissipation rate (m²/s³).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub epsilon: Option<f64>,
    /// Vapour pressure of the liquid (Pa; with cavitation).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_pressure: Option<f64>,
    /// Cavitation number K = (p₁ − p_v)/(p₁ − p₂) (Nurick 1976).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cavitation_number: Option<f64>,
    /// Start and end of the averaging (s; both 0 for a steady run).
    #[serde(default)]
    pub averaged: [f64; 2],
    /// Samples in the mean.
    #[serde(default)]
    pub samples: usize,
    /// Standard deviation of the mass flow over the samples (kg/s).
    #[serde(default)]
    pub mass_flow_deviation: f64,
}

impl NozzleRecord {
    /// The coefficients from the fluxes of the whole hole: sets
    /// `hole_diameter`, the three coefficients, the exit velocity and the
    /// cavitation number.
    pub fn complete(&mut self) {
        self.hole_diameter = (4.0 * self.area / std::f64::consts::PI).sqrt();
        let dp = self.upstream_pressure - self.downstream_pressure;
        let bernoulli = (2.0 * dp.max(0.0) / self.liquid_density).sqrt();
        self.exit_velocity = self.momentum_flux / self.mass_flow;
        self.discharge_coefficient = self.mass_flow / (self.area * self.liquid_density * bernoulli);
        self.velocity_coefficient = self.exit_velocity / bernoulli;
        self.area_contraction = self.mass_flow * self.mass_flow
            / (self.liquid_density * self.momentum_flux * self.area);
        self.cavitation_number = self
            .vapour_pressure
            .map(|p_v| (self.upstream_pressure - p_v) / dp);
    }

    /// The values an injector takes must be usable numbers.
    fn check(&self) -> Result<()> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        for (k, v) in [
            ("hole_diameter", self.hole_diameter),
            ("mass_flow", self.mass_flow),
            ("discharge_coefficient", self.discharge_coefficient),
            ("area_contraction", self.area_contraction),
        ] {
            if !pos(v) {
                bail!("nozzle {}: {k} {v} must be positive and finite", self.name);
            }
        }
        for (k, v) in [("k", self.k), ("epsilon", self.epsilon)] {
            if v.is_some_and(|x| !(x.is_finite() && x >= 0.0)) {
                bail!("nozzle {}: {k} must be zero or positive", self.name);
            }
        }
        // (round-off of a uniform exit profile)
        if self.area_contraction > 1.0 + 1e-6 {
            bail!(
                "nozzle {}: area_contraction {} is above 1",
                self.name,
                self.area_contraction
            );
        }
        Ok(())
    }
}

impl NozzleFile {
    /// The file of a run.
    pub fn new(case: &str, nozzles: Vec<NozzleRecord>) -> Self {
        Self {
            format: FORMAT.into(),
            version: VERSION,
            case: case.into(),
            nozzles,
        }
    }

    /// Reads and checks a file.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("nozzle_file {}: {e}", path.display()))?;
        Self::parse(&text).map_err(|e| anyhow::anyhow!("nozzle_file {}: {e:#}", path.display()))
    }

    /// Parses and checks the text of a file.
    pub fn parse(text: &str) -> Result<Self> {
        let f: Self = serde_json::from_str(text)?;
        if f.format != FORMAT {
            bail!("format `{}` is not `{FORMAT}`", f.format);
        }
        if f.version != VERSION {
            bail!(
                "version {} is not {VERSION}, the one this version reads",
                f.version
            );
        }
        if f.nozzles.is_empty() {
            bail!("it holds no nozzle");
        }
        for n in &f.nozzles {
            n.check()?;
        }
        Ok(f)
    }

    /// The hole `name`; without a name the only hole of the file, else the
    /// one named as the device hole of the injector (`<injector>/<hole>`).
    pub fn pick(&self, name: Option<&str>, injector: &str) -> Result<&NozzleRecord> {
        if name.is_none() && self.nozzles.len() == 1 {
            return Ok(&self.nozzles[0]);
        }
        let want = name.unwrap_or_else(|| injector.rsplit('/').next().unwrap_or(injector));
        self.nozzles.iter().find(|n| n.name == want).ok_or_else(|| {
            let names: Vec<&str> = self.nozzles.iter().map(|n| n.name.as_str()).collect();
            anyhow::anyhow!(
                "no nozzle `{want}` in the file (it has {}); give nozzle_name",
                names.join(", ")
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record() -> NozzleRecord {
        let mut r = NozzleRecord {
            name: "a".into(),
            area: 3e-8,
            liquid_density: 700.0,
            upstream_pressure: 1e8,
            downstream_pressure: 1e7,
            vapour_pressure: Some(1e3),
            ..Default::default()
        };
        let u = 450.0;
        // the liquid core over 80 % of the exit, vapour without mass around
        r.mass_flow = 700.0 * 0.8 * 3e-8 * u;
        r.momentum_flux = r.mass_flow * u;
        r.complete();
        r
    }

    /// A liquid core of the share 0.8 with a uniform speed: C_a = 0.8,
    /// C_v = u/U_B, C_d = C_a C_v.
    #[test]
    fn coefficients_of_a_contracted_jet() {
        let r = record();
        let ub = (2.0 * 9e7 / 700.0_f64).sqrt();
        assert!((r.area_contraction - 0.8).abs() < 1e-12);
        assert!((r.velocity_coefficient - 450.0 / ub).abs() < 1e-12);
        assert!(
            (r.discharge_coefficient - r.area_contraction * r.velocity_coefficient).abs() < 1e-12
        );
        assert!((r.exit_velocity - 450.0).abs() < 1e-9);
        assert!((r.cavitation_number.unwrap() - (1e8 - 1e3) / 9e7).abs() < 1e-12);
    }

    #[test]
    fn files_round_trip_and_bad_ones_are_refused() {
        let f = NozzleFile::new("case", vec![record()]);
        let text = serde_json::to_string(&f).unwrap();
        assert_eq!(NozzleFile::parse(&text).unwrap(), f);
        for (from, to) in [
            (FORMAT, "other"),
            ("\"version\":1", "\"version\":2"),
            ("\"area_contraction\":0.8", "\"area_contraction\":1.8"),
            ("\"area_contraction\":0.8", "\"area_contraction\":-1"),
        ] {
            let broken = text.replace(from, to);
            assert_ne!(broken, text, "{from}");
            assert!(NozzleFile::parse(&broken).is_err(), "{to}");
        }
        assert!(NozzleFile::parse("{").is_err());
        assert!(
            NozzleFile::parse(&text.replace(&text[text.find("[{").unwrap()..], "[]}")).is_err()
        );
    }

    #[test]
    fn a_hole_is_picked_by_its_name() {
        let mut b = record();
        b.name = "2".into();
        let one = NozzleFile::new("c", vec![record()]);
        let two = NozzleFile::new("c", vec![record(), b]);
        assert_eq!(one.pick(None, "whatever").unwrap().name, "a");
        assert_eq!(two.pick(Some("a"), "x").unwrap().name, "a");
        assert_eq!(two.pick(None, "d/2").unwrap().name, "2");
        assert!(two.pick(None, "d/3").is_err());
        assert!(one.pick(Some("b"), "x").is_err());
    }
}
