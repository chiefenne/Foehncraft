//! The reduced fluidized bed (step 35, Level 3A, BFB-6a, D463): a 0D
//! well-stirred bed whose temperature is preset (from plant data, the
//! practice of the published industrial method: the freeboard by CFD, the
//! bed by a reduced model at a given temperature).
//!
//! # The model
//!
//! The bed converts the fuel it is fed as the surrogate does (BFB-2a,
//! [`super::surrogate`]): the moisture and the volatiles leave as gas, the
//! declared share of the char burns in the bed to CO and CO₂, the ash (and
//! the unburnt char) leave as a solid at the bed temperature T_b. What is
//! **not** declared in preset mode is the share f of the combustible
//! volatiles (CH₄, CO, H₂, …) that burns to CO₂ and H₂O in the bed and its
//! splash zone: it is the unknown that closes the energy balance of the bed
//! at T_b,
//!
//!   Q_bed(f) = ṁ_f h_fuel + Ḣ_fluidising − Ḣ_gas(T_b, f) − Ḣ_residue(T_b)
//!            = Q_rad + Q_tubes + Q_walls + Q_other,
//!
//! with the heat routes of `[bed.heat]`: the net radiation the bed surface
//! sends to the freeboard Q_rad = ε A (σ T_b⁴ − G) (G the incident flux;
//! in a coupled flow case the emission and the absorbed part the radiation
//! of the freeboard computes on the bed boundary), immersed tubes and walls
//! as conductances UA (T_b − T), and a declared rest. At a fixed T_b every
//! enthalpy flow is linear in the moles of the gas and the moles are
//! affine in f, so Q_bed is affine in f and the solve is exact: two
//! evaluations of the surrogate bed stream (f = 0 and f = f_max) and one at
//! the solution. The gas leaves at T_b exactly; the bed's own balance
//! closes to round-off whenever f lies inside its bounds.
//!
//! **Bounds.** f ≤ f_max = min(1, (Ȯ₂ supplied − Ȯ₂ to char) / Ȯ₂ for all
//! volatiles): the bed cannot burn more than its fluidising gas brings
//! oxygen for. When even f_max does not release enough heat the bed is
//! *oxygen-limited* (or has burnt all its volatiles) and cannot hold T_b:
//! f = f_max and the report gives the heat it lacks; when f = 0 releases
//! too much (the char alone heats the bed above T_b) the bed is *too hot*:
//! f = 0 and the report gives the surplus. Both are FUE004 warnings; the
//! computed bed temperature (the second closure of D463) is the fix that
//! comes next.
//!
//! The particle kernel (BFB-5) is not called: a steady bed converts all it
//! is fed, so the rates set only the char inventory of the bed (and its
//! heat capacity in a transient), which the preset mode does not need.

use super::surrogate::{self as su, BedStream, SurrogateCase};
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// Stefan–Boltzmann constant (W/(m² K⁴)), CODATA 2018 (exact in SI).
pub const SIGMA: f64 = 5.670_374_419e-8;

fn bad(key: impl Into<String>, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::FUEL_BED, msg).key(key))
}

/// A heat exchange UA (T_bed − T).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Exchange {
    /// UA (W/K).
    pub conductance: f64,
    /// The temperature on the other side (K): water and steam in the
    /// tubes, the outside of the walls.
    pub temperature: f64,
}

/// `[bed.heat]`: the routes the heat of the bed leaves by.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BedHeat {
    /// The area of the bed surface (m²) for its radiation exchange. A
    /// coupled bed takes the area of its boundary (and checks this one
    /// against it, within 1e-6, when it is given).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_area: Option<f64>,
    /// The emissivity of the bed surface (default 1: a bubbling bed with
    /// its splash is close to black). Stand-alone only: a coupled bed takes
    /// the emission and the absorption the radiation of the freeboard
    /// computes on its boundary.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity: Option<f64>,
    /// The radiation incident on the bed surface from the freeboard
    /// (W/m², default 0): the stand-alone model, and the start of a
    /// coupled bed before the first radiation call of the flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub incident_radiation: Option<f64>,
    /// Tubes immersed in the bed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tubes: Option<Exchange>,
    /// The walls around the bed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub walls: Option<Exchange>,
    /// Any other heat that leaves the bed (W; negative: comes in).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub other: Option<f64>,
}

/// The radiation of the bed surface: declared, or from the freeboard.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Radiation {
    /// ε A (σ T_b⁴ − G) from `[bed.heat]`.
    Declared,
    /// From the radiation of a coupled flow (W): the emission of the bed
    /// boundary at T_b and the part of the incident radiation it absorbs.
    Coupled {
        /// Emitted by the bed surface (W).
        emitted: f64,
        /// Absorbed by it (W).
        absorbed: f64,
        /// Its area (m²).
        area: f64,
    },
}

/// Why the burnt share sits on a bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Limit {
    /// Inside its bounds: the bed holds T_b.
    None,
    /// f = 0 and the bed still releases more than its routes take.
    TooHot,
    /// f = f_max < 1: the oxygen of the fluidising gas is used up.
    Oxygen,
    /// f = 1: every combustible volatile burns in the bed and it is not
    /// enough.
    Volatiles,
}

/// One row of the bed balance (W, into the bed positive).
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Row {
    /// What it is.
    pub name: String,
    /// The heat or enthalpy flow (W).
    pub value: f64,
}

/// The radiation exchange of the bed surface.
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct RadiationReport {
    /// `declared` or `coupled`.
    pub mode: String,
    /// The bed surface area (m²; 0: no radiation exchange).
    pub area: f64,
    /// Its emissivity (1 for a coupled bed: the opening of the
    /// freeboard radiation is black).
    pub emissivity: f64,
    /// The incident flux (W/m²; coupled: the absorbed over ε A).
    pub incident: f64,
    /// Emitted (W).
    pub emitted: f64,
    /// Absorbed (W).
    pub absorbed: f64,
    /// Net to the freeboard, emitted − absorbed (W).
    pub net_out: f64,
}

/// The report of the bed model (`fuel.bed`).
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct BedReport {
    /// `foehncraft.fuel-bed`.
    pub format: &'static str,
    /// The fuel's name.
    pub name: String,
    /// The mechanism.
    pub mechanism: String,
    /// The preset bed temperature (K): the gas leaves at it.
    pub temperature: f64,
    /// The share of the combustible volatiles burnt in the bed, solved.
    pub volatiles_burnt: f64,
    /// Its upper bound from the oxygen of the fluidising gas.
    pub volatiles_burnt_max: f64,
    /// Why it sits on a bound, if it does.
    pub limit: Limit,
    /// dQ_bed/df: the heat the burnt volatiles release in the bed at T_b
    /// (W per unit share).
    pub heat_per_share: f64,
    /// Q_bed at f = 0 (W): Q_bed(f) = this + f · `heat_per_share`.
    pub heat_at_none_burnt: f64,
    /// The heat the routes take: radiation, tubes, walls, other (W).
    pub heat_out: f64,
    /// The radiation of the bed surface.
    pub radiation: RadiationReport,
    /// The balance of the bed (W, into the bed positive): fuel,
    /// fluidising gas, gas out, residue out, radiation, tubes, walls,
    /// other. Their sum is the `imbalance`.
    pub balance: Vec<Row>,
    /// Σ of the rows (W): zero to round-off unless `limit` is set, then
    /// the heat the bed has too much (> 0: too hot) or lacks (< 0:
    /// oxygen-limited) to hold T_b.
    pub imbalance: f64,
    /// |imbalance| over the heat input of the fuel.
    pub imbalance_share: f64,
    /// The share of the fuel's heating value released in the bed: 1 −
    /// (heating value of the gas + unburnt char) / fuel heat input.
    pub released_in_bed: f64,
    /// The bed stream at the solved share (the surrogate's, at T_b).
    pub stream: BedStream,
    /// The TOML fragment of the bed inlet.
    pub boundary_toml: String,
    /// Notes.
    pub notes: Vec<String>,
}

/// The fixed part of a bed: the surrogate case and its folder.
#[derive(Debug, Clone)]
pub struct BedModel {
    case: SurrogateCase,
    base: Option<std::path::PathBuf>,
}

impl BedModel {
    /// The bed of a surrogate case file with `[bed]` (and `[bed.heat]`).
    pub fn new(case: SurrogateCase, base: Option<std::path::PathBuf>) -> Result<Self> {
        let Some(b) = &case.bed else {
            return Err(bad(
                "bed",
                "the bed model needs a [bed] table (measured operating data, assumed char share)",
            ));
        };
        let h = b.heat.clone().unwrap_or_default();
        let pos = |v: Option<f64>, key: &str, zero_ok: bool| -> Result<()> {
            if let Some(x) = v
                && !(x.is_finite() && (x > 0.0 || (zero_ok && x == 0.0)))
            {
                return Err(bad(
                    format!("bed.heat.{key}"),
                    format!("must be {} (got {x})", if zero_ok { "≥ 0" } else { "> 0" }),
                ));
            }
            Ok(())
        };
        pos(h.surface_area, "surface_area", true)?;
        pos(h.incident_radiation, "incident_radiation", true)?;
        if let Some(e) = h.emissivity
            && !(e > 0.0 && e <= 1.0)
        {
            return Err(bad(
                "bed.heat.emissivity",
                format!("must lie in (0, 1] (got {e})"),
            ));
        }
        for (key, x) in [("tubes", h.tubes), ("walls", h.walls)] {
            if let Some(x) = x {
                pos(Some(x.conductance), &format!("{key}.conductance"), true)?;
                pos(Some(x.temperature), &format!("{key}.temperature"), false)?;
            }
        }
        if let Some(o) = h.other
            && !o.is_finite()
        {
            return Err(bad("bed.heat.other", "must be a finite number of watts"));
        }
        if (h.incident_radiation.is_some() || h.emissivity.is_some()) && h.surface_area.is_none() {
            return Err(bad(
                "bed.heat.surface_area",
                "the radiation exchange of the bed (`incident_radiation`, `emissivity`) needs the \
                 area of its surface",
            ));
        }
        Ok(Self { case, base })
    }

    /// The surrogate case.
    pub fn case(&self) -> &SurrogateCase {
        &self.case
    }

    fn bed(&self) -> &su::BedSection {
        self.case.bed.as_ref().expect("checked in new")
    }

    /// The preset bed temperature (K).
    pub fn temperature(&self) -> f64 {
        self.bed().measured.temperature
    }

    /// The `[bed.heat]` table (empty when not given).
    pub fn heat(&self) -> BedHeat {
        self.bed().heat.clone().unwrap_or_default()
    }

    /// The surrogate (and its bed stream) at the burnt share `f`.
    pub fn at(&self, f: f64) -> Result<su::Surrogate> {
        let mut c = self.case.clone();
        if let Some(b) = c.bed.as_mut() {
            b.assumed.volatiles_burnt = Some(f);
        }
        su::compute(&c, self.base.as_deref())
    }

    /// The radiation exchange of the bed surface for `rad`.
    pub fn radiation(&self, rad: Radiation, notes: &mut Vec<String>) -> RadiationReport {
        let tb = self.temperature();
        let h = self.heat();
        match rad {
            Radiation::Declared => {
                let area = h.surface_area.unwrap_or(0.0);
                let eps = h.emissivity.unwrap_or(1.0);
                let g = h.incident_radiation.unwrap_or(0.0);
                let emitted = eps * SIGMA * tb.powi(4) * area;
                let absorbed = eps * g * area;
                if area == 0.0 {
                    notes.push(
                        "no radiation exchange of the bed surface ([bed.heat] surface_area not \
                         given)"
                            .into(),
                    );
                }
                RadiationReport {
                    mode: "declared".into(),
                    area,
                    emissivity: eps,
                    incident: g,
                    emitted,
                    absorbed,
                    net_out: emitted - absorbed,
                }
            }
            Radiation::Coupled {
                emitted,
                absorbed,
                area,
            } => RadiationReport {
                mode: "coupled".into(),
                area,
                emissivity: 1.0,
                incident: if area > 0.0 { absorbed / area } else { 0.0 },
                emitted,
                absorbed,
                net_out: emitted - absorbed,
            },
        }
    }

    /// The heat the tubes, the walls and the declared rest take (W).
    pub fn routes(&self) -> (f64, f64, f64) {
        let tb = self.temperature();
        let h = self.heat();
        (
            h.tubes
                .map_or(0.0, |x| x.conductance * (tb - x.temperature)),
            h.walls
                .map_or(0.0, |x| x.conductance * (tb - x.temperature)),
            h.other.unwrap_or(0.0),
        )
    }

    /// The balance rows of the bed with the stream `st` and the radiation
    /// `radiation` (W, into the bed positive) and their exact sum.
    pub fn balance(&self, st: &BedStream, radiation: &RadiationReport) -> (Vec<Row>, f64) {
        let (q_tubes, q_walls, q_other) = self.routes();
        let row = |name: &str, value: f64| Row {
            name: name.into(),
            value,
        };
        let balance = vec![
            row("fuel", st.enthalpy_fuel),
            row("fluidising gas", st.enthalpy_fluidising),
            row("gas out", -st.enthalpy_gas),
            row("residue out", -st.enthalpy_residue),
            row("radiation from the freeboard", -radiation.net_out),
            row("tubes", -q_tubes),
            row("walls", -q_walls),
            row("other", -q_other),
        ];
        let v: Vec<f64> = balance.iter().map(|r| r.value).collect();
        let sum = foehncraft_core::exact::exact_sum(&v);
        (balance, sum)
    }

    /// The bed solved with the radiation `rad`.
    pub fn solve(&self, rad: Radiation) -> Result<BedReport> {
        let tb = self.temperature();
        let mut notes = Vec::new();
        if self.bed().assumed.volatiles_burnt.is_some() {
            notes.push(
                "[bed.assumed] volatiles_burnt is replaced: the preset bed temperature fixes it"
                    .into(),
            );
        }
        let radiation = self.radiation(rad, &mut notes);
        let (q_tubes, q_walls, q_other) = self.routes();
        let heat_out = radiation.net_out + q_tubes + q_walls + q_other;

        // Q_bed is affine in f at a fixed T_b: f = 0 and f = f_max
        let s0 = self.at(0.0)?;
        let b0 = s0.bed.as_ref().expect("a bed stream");
        let spare = (b0.oxygen_supplied - b0.oxygen_to_char).max(0.0);
        let f_max = if b0.oxygen_to_all_volatiles > 0.0 {
            (spare / b0.oxygen_to_all_volatiles).min(1.0)
        } else {
            0.0
        };
        let q0 = b0.heat_from_bed;
        let (f, limit, dq) = if f_max > 0.0 {
            let s1 = self.at(f_max)?;
            let q1 = s1.bed.as_ref().expect("a bed stream").heat_from_bed;
            let dq = (q1 - q0) / f_max;
            let f = (heat_out - q0) / dq;
            if !(dq > 0.0) {
                return Err(bad(
                    "bed",
                    "burning the volatiles in the bed releases no heat at the bed temperature",
                ));
            }
            if f < 0.0 {
                (0.0, Limit::TooHot, dq)
            } else if f > f_max {
                let l = if f_max < 1.0 {
                    Limit::Oxygen
                } else {
                    Limit::Volatiles
                };
                (f_max, l, dq)
            } else {
                (f, Limit::None, dq)
            }
        } else if heat_out < q0 {
            (0.0, Limit::TooHot, 0.0)
        } else {
            (0.0, Limit::Oxygen, 0.0)
        };
        let s = if f == 0.0 { s0 } else { self.at(f)? };
        let st = s.bed.clone().expect("a bed stream");
        let (balance, imbalance) = self.balance(&st, &radiation);
        let fuel_in = st.fuel_heat_input;
        // the heating value of the unburnt char: C + O2 -> CO2 at 298.15 K
        let mech = crate::chemistry::mechanism::Mechanism::load(
            &self.case.fuel.mechanism,
            self.base.as_deref(),
        )?;
        let co2 = su::species_data(&mech, "CO2")?;
        let lhv_c = -su::h_molar(&co2, su::T_REF) / crate::species::atomic_weight("C");
        let released = 1.0 - (st.heating_value_of_gas + st.char_unburnt * lhv_c) / fuel_in;
        match limit {
            Limit::None => {}
            Limit::TooHot => notes.push(format!(
                "the bed is too hot: with no volatiles burnt in it, it still releases {:.4} MW \
                 more than its routes take to hold {tb:.2} K; burn less char in the bed, take \
                 more heat out (tubes) or let the bed temperature follow (computed mode)",
                imbalance / 1e6
            )),
            Limit::Oxygen => notes.push(format!(
                "the bed is oxygen-limited: burning the {:.4} of the volatiles its fluidising gas \
                 has oxygen for leaves it {:.4} MW short of holding {tb:.2} K; fluidise with more \
                 air, burn more char to CO, or take less heat out",
                f_max,
                -imbalance / 1e6
            )),
            Limit::Volatiles => notes.push(format!(
                "all the volatiles burn in the bed and it is still {:.4} MW short of holding \
                 {tb:.2} K",
                -imbalance / 1e6
            )),
        }
        notes.extend(s.notes.iter().cloned());
        Ok(BedReport {
            format: "foehncraft.fuel-bed",
            name: s.name.clone(),
            mechanism: s.mechanism.clone(),
            temperature: tb,
            volatiles_burnt: f,
            volatiles_burnt_max: f_max,
            limit,
            heat_per_share: dq,
            heat_at_none_burnt: q0,
            heat_out,
            radiation,
            balance,
            imbalance,
            imbalance_share: imbalance.abs() / fuel_in,
            released_in_bed: released,
            stream: st,
            boundary_toml: s.boundary_toml.clone().unwrap_or_default(),
            notes,
        })
    }
}

/// Reads a bed case file: the surrogate format with `[bed]` and
/// `[bed.heat]`.
pub fn read(path: &std::path::Path) -> Result<BedModel> {
    let (c, base) = su::read(path)?;
    BedModel::new(c, base)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn case(heat: &str) -> BedModel {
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
            [bed]
            boundary = "ymin"
            [bed.measured]
            fuel_mass_flow = 0.6
            temperature = 1123.15
            fluidising_mass_flow = 2.2
            fluidising_temperature = 473.15
            [bed.assumed]
            char_burnt = 1.0
            char_to_co = 0.5
            [bed.heat]
            {heat}
            "#
        );
        BedModel::new(toml::from_str(&text).expect("parses"), None).expect("valid")
    }

    #[test]
    fn the_preset_bed_closes_its_balance_at_its_temperature() {
        let b = case("surface_area = 6.0\nincident_radiation = 150000.0");
        let r = b.solve(Radiation::Declared).expect("solves");
        assert_eq!(r.limit, Limit::None, "{:?}", r.notes);
        assert!(r.volatiles_burnt > 0.0 && r.volatiles_burnt < r.volatiles_burnt_max);
        assert!(r.imbalance_share < 1e-12, "{}", r.imbalance_share);
        assert_eq!(r.stream.temperature, 1123.15);
        assert!(r.stream.closure.iter().all(|c| c.relative < 1e-12));
        // the surrogate's own heat from the bed is the routes' heat
        assert!((r.stream.heat_from_bed - r.heat_out).abs() < 1e-9 * r.stream.fuel_heat_input);
    }

    #[test]
    fn more_incident_radiation_burns_less_in_the_bed_linearly() {
        let f = |g: f64| {
            case(&format!("surface_area = 6.0\nincident_radiation = {g}"))
                .solve(Radiation::Declared)
                .expect("solves")
        };
        let (a, b) = (f(100_000.0), f(200_000.0));
        // df/dG = −ε A / (dQ/df)
        let slope = (b.volatiles_burnt - a.volatiles_burnt) / 100_000.0;
        let expect = -6.0 / a.heat_per_share;
        assert!(
            (slope - expect).abs() < 1e-9 * expect.abs(),
            "{slope} vs {expect}"
        );
    }

    #[test]
    fn the_bounds_are_reported() {
        // a large tube bank takes more than burning all the volatiles gives
        let r = case("tubes = { conductance = 1.0e4, temperature = 573.15 }")
            .solve(Radiation::Declared)
            .expect("solves");
        assert!(
            matches!(r.limit, Limit::Oxygen | Limit::Volatiles),
            "{:?}",
            r.limit
        );
        assert!(r.imbalance < 0.0);
        // a hot freeboard: the bed takes in more than the char releases
        let r = case("surface_area = 6.0\nincident_radiation = 1.0e6")
            .solve(Radiation::Declared)
            .expect("solves");
        assert_eq!(r.limit, Limit::TooHot);
        assert_eq!(r.volatiles_burnt, 0.0);
        assert!(r.imbalance > 0.0);
    }
}
