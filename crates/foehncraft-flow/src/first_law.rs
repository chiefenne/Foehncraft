//! First-law summary of the energy ledger (on top of D88, D119): the
//! accounts of the ledger regrouped as
//!
//! Balance = E_in − E_out + E_source + E_work − dE/dt,
//!
//! for the whole domain in total energy (thermal plus kinetic) and for each
//! region of a conjugate case in thermal energy.
//!
//! * **E_in, E_out** (both ≥ 0): what crosses the true boundaries of the
//!   region, per boundary and term: conduction, the enthalpy and the kinetic
//!   energy the flow carries, thermal radiation; for a region also the heat
//!   through its interfaces.
//! * **E_source**: volume terms: heat sources (q''' of the case and, with
//!   `viscous_heating`, Φ), the heat release of the reactions of a reacting
//!   flow (its own row, `reaction heat release`), thermal radiation absorbed
//!   less emitted, latent heat, the heat a spray or a water circuit
//!   exchanges, and the viscous dissipation that leaves the kinetic energy
//!   (with `viscous_heating` it returns as heat inside `heat sources`;
//!   without, it is lost from the model).
//! * **E_work**: the work on the fluid: pressure and viscous work at the
//!   boundaries (turning walls of rotors included, their shaft power listed
//!   as a part), body forces and the drives of periodic pairs.
//! * **dE/dt**: the change of the thermal and kinetic content.
//!
//! A case with a spray and the energy equation gets a third kind of
//! summary, `gas + liquid` ([`gas_liquid`]): the domain of the gas and the
//! enthalpy account of the liquid of the parcels together. The heat the
//! two exchange (pair 2804) is then internal, the liquid injected and the
//! liquid that leaves the flow cross the boundary, the change of the
//! liquid's enthalpy joins the storage, and the latent heat of the vapour
//! (evaporation positive, condensation negative) is listed inside. The
//! liquid's enthalpy has the liquid at 0 K as its reference; the row
//! `spray vapour enthalpy` of the gas carries the vapour from that
//! reference to the gas's, so the two-phase sum closes as the gas and the
//! liquid each close.
//!
//! Interfaces of a conjugate case are internal: listed, not summed. The
//! balance of the domain holds the closure error of the heat balance and the
//! numerical dissipation of the kinetic energy (D90), so it is not zero to
//! round-off where the kinetic-energy ledger has numerical dissipation; it
//! is listed among the internal rows.
//!
//! The summary only regroups terms of the ledger: every number is a term
//! of an account in `flow.json` (`balance.last.ledger`).

use crate::balance::{Account, Balance, TermKind, names};
use serde::Serialize;

/// The group of a row of the summary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Group {
    /// Into the region through a boundary (≥ 0).
    In,
    /// Out of the region through a boundary (≥ 0).
    Out,
    /// A volume source or sink.
    Source,
    /// Work on the fluid.
    Work,
    /// Change of the content.
    Storage,
    /// Inside the region: listed, not summed (interfaces, the numerical
    /// dissipation, breakdowns of other rows).
    Internal,
}

/// One row of the summary: a term of the ledger.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Row {
    /// Its group.
    pub group: Group,
    /// What it is.
    pub name: String,
    /// The boundary, for a boundary term.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub boundary: Option<String>,
    /// Its value (W, or J over a run); E_in and E_out rows are ≥ 0.
    pub value: f64,
}

/// The first-law summary of one region.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct FirstLaw {
    /// `domain` or the region of a conjugate case.
    pub region: String,
    /// `total` (thermal plus kinetic), `thermal` (a region) or `kinetic`
    /// (a case without the energy equation).
    pub energy: String,
    /// W (a state or a time step) or J (a run).
    pub unit: String,
    /// The totals of the groups.
    pub e_in: f64,
    /// What leaves through the boundaries (≥ 0).
    pub e_out: f64,
    /// The volume sources (signed).
    pub e_source: f64,
    /// Of `e_source`, the heat release of the reactions of a reacting
    /// flow (zero without reactions).
    pub e_reaction: f64,
    /// Of `e_source`, thermal radiation absorbed less emitted in the
    /// volume (zero without radiation; what radiation takes out through a
    /// boundary is in `e_out`).
    pub e_radiation: f64,
    /// The work on the fluid (signed).
    pub e_work: f64,
    /// The change of the content, dE/dt (or ΔE over a run).
    pub storage: f64,
    /// E_in − E_out + E_source + E_work − dE/dt.
    pub balance: f64,
    /// The balance over the largest of E_in, E_out, |E_source|, |E_work|,
    /// |dE/dt| (for a region: at least the largest of the domain; zero
    /// when all are zero).
    pub relative: f64,
    /// Of the balance, the numerical dissipation of the kinetic energy
    /// (D90; zero for a region).
    pub numerical_dissipation: f64,
    /// The rows, by group in the order above.
    pub rows: Vec<Row>,
    /// The largest of E_in, E_out, |E_source|, |E_work|, |dE/dt|.
    #[serde(skip)]
    pub scale: f64,
    /// The all-speed form (step 33, stage AS4): the summary is that of the
    /// conserved total energy Σ V (ρ (h_s + ½|u|²) − p), from the terms of
    /// the temperature equation alone (module documentation).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub conservative: bool,
    /// The low-Mach form of a closed volume in a time step: the thermal
    /// part is the internal energy U = H − p₀V, and the work of p₀ on the
    /// moving walls is in E_work ([`internal_rows`]).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub internal_energy: bool,
}

impl FirstLaw {
    fn new(region: &str, energy: &str, unit: &str) -> Self {
        Self {
            region: region.into(),
            energy: energy.into(),
            unit: unit.into(),
            ..Default::default()
        }
    }

    fn push(&mut self, group: Group, name: &str, boundary: Option<&str>, value: f64) {
        self.rows.push(Row {
            group,
            name: name.into(),
            boundary: boundary.map(Into::into),
            value,
        });
    }

    /// A boundary term: into E_in or E_out by its sign.
    fn crossing(&mut self, name: &str, boundary: &str, value: f64) {
        if value >= 0.0 {
            self.push(Group::In, name, Some(boundary), value);
        } else {
            self.push(Group::Out, name, Some(boundary), -value);
        }
    }

    /// A row worth printing in the log and the report: above the round-off
    /// of the summary (the zero rows and the round-off of symmetry and
    /// wedge faces stay in `flow.json`).
    fn shown(&self, r: &Row) -> bool {
        r.value.abs() > 1e-12 * self.scale
    }

    /// Sums the groups and closes.
    fn close(mut self) -> Self {
        let sum = |g: Group| {
            self.rows
                .iter()
                .filter(|r| r.group == g)
                .map(|r| r.value)
                .collect::<Vec<_>>()
        };
        let total = |v: Vec<f64>| foehncraft_core::exact::exact_sum(&v);
        self.e_in = total(sum(Group::In));
        self.e_out = total(sum(Group::Out));
        self.e_source = total(sum(Group::Source));
        let named = |n: &str| {
            self.rows
                .iter()
                .filter(|r| r.group == Group::Source && r.name == n)
                .map(|r| r.value)
                .collect::<Vec<_>>()
        };
        self.e_reaction = total(named(names::REACTION_HEAT));
        self.e_radiation = total(named(names::RADIATION));
        self.e_work = total(sum(Group::Work));
        self.storage = total(sum(Group::Storage));
        self.balance = self.e_in - self.e_out + self.e_source + self.e_work - self.storage;
        let scale = self
            .e_in
            .max(self.e_out)
            .max(self.e_source.abs())
            .max(self.e_work.abs())
            .max(self.storage.abs());
        self.relative = if scale > 0.0 {
            self.balance / scale
        } else {
            0.0
        };
        self.scale = scale;
        // the groups in their order, each in booking order
        let order = |g: Group| match g {
            Group::In => 0,
            Group::Out => 1,
            Group::Source => 2,
            Group::Work => 3,
            Group::Storage => 4,
            Group::Internal => 5,
        };
        self.rows.sort_by_key(|r| order(r.group));
        self
    }
}

/// The thermal terms of an account into `fl`: boundary terms (the
/// interfaces of a region, booked as exchange pairs on a boundary,
/// included) by sign, volume terms as sources, internal terms and parts as
/// internal rows.
fn thermal_rows(fl: &mut FirstLaw, a: &Account) {
    for t in &a.terms {
        match (t.kind, t.boundary.as_deref()) {
            (TermKind::Part | TermKind::Internal, _) => {
                fl.push(Group::Internal, &t.name, t.boundary.as_deref(), t.value)
            }
            (_, Some(b)) => fl.crossing(&t.name, b, t.value),
            (_, None) => fl.push(Group::Source, &t.name, None, t.value),
        }
    }
    fl.push(
        Group::Storage,
        "thermal energy",
        None,
        a.storage.unwrap_or(0.0),
    );
}

/// The summary of the whole domain from the accounts of a balance: total
/// energy (the thermal account of the energy equation and the kinetic
/// energy), or the kinetic energy alone without the energy equation.
/// `viscous_heating`: Φ is a heat source of the energy equation.
pub fn domain(b: &Balance, unit: &str, viscous_heating: bool) -> FirstLaw {
    let find = |q: &str| {
        b.accounts
            .iter()
            .find(|a| a.quantity == q && a.region == "domain")
    };
    let thermal = find(names::THERMAL);
    let kinetic = find(names::KINETIC);
    // the all-speed form (step 33, stage AS4)
    if let Some(a) = thermal
        && a.term(names::TOTAL_SOURCE, None).is_some()
    {
        return total_energy(b, a, kinetic, unit);
    }
    let mut fl = FirstLaw::new(
        "domain",
        if thermal.is_some() {
            "total"
        } else {
            "kinetic"
        },
        unit,
    );
    match thermal {
        Some(a) if a.term(names::COMPRESSION, None).is_some() => internal_rows(&mut fl, a),
        Some(a) => thermal_rows(&mut fl, a),
        None => {}
    }
    if let Some(a) = kinetic {
        for t in &a.terms {
            match (t.name.as_str(), t.boundary.as_deref()) {
                (names::CONVECTED, Some(bn)) => {
                    fl.crossing("kinetic energy convected", bn, t.value)
                }
                (names::PRESSURE_WORK | names::VISCOUS_WORK, Some(bn)) => {
                    if t.value != 0.0 {
                        fl.push(Group::Work, &t.name, Some(bn), t.value);
                    }
                }
                (names::BODY_FORCE, None) => {
                    fl.push(Group::Work, "body force and drives", None, t.value)
                }
                (names::VISCOUS_DISSIPATION, None) => fl.push(
                    Group::Source,
                    if thermal.is_none() {
                        "viscous dissipation"
                    } else if viscous_heating {
                        "viscous dissipation, kinetic to heat"
                    } else {
                        "viscous dissipation, lost (viscous_heating off)"
                    },
                    None,
                    t.value,
                ),
                _ if t.kind == TermKind::Part || t.kind == TermKind::Internal => {}
                (_, Some(bn)) => fl.crossing(&t.name, bn, t.value),
                (_, None) => fl.push(Group::Source, &t.name, None, t.value),
            }
        }
        fl.push(
            Group::Storage,
            "kinetic energy",
            None,
            a.storage.unwrap_or(b.kinetic_energy.storage),
        );
        for s in &b.shafts {
            fl.push(
                Group::Internal,
                &format!("of the work: shaft of {}", s.rotor),
                None,
                s.power,
            );
        }
        fl.push(
            Group::Internal,
            "numerical dissipation (kinetic, in the balance)",
            None,
            b.kinetic_energy.numerical_dissipation,
        );
        fl.numerical_dissipation = b.kinetic_energy.numerical_dissipation;
    }
    let mut fl = fl.close();
    // the internal energy of a closed volume: its storage is the
    // difference of two larger rows, the enthalpy and p₀V (a gas
    // compressed by a piston stores γ/(γ − 1) times its work as enthalpy),
    // so the balance is measured against the largest of them as well
    if fl.internal_energy {
        let largest = fl
            .rows
            .iter()
            .filter(|r| r.group == Group::Storage)
            .fold(fl.scale, |m, r| m.max(r.value.abs()));
        if largest > fl.scale {
            fl.scale = largest;
            fl.relative = fl.balance / largest;
        }
    }
    fl
}

/// The thermal rows of the low-Mach form of a closed volume in a time step
/// (the account `a` holds the parts of [`crate::scalar::CompressionWork`]):
/// the first law of the internal energy U = H − p₀V,
///
/// * E_source: the heat sources less the pressure work V dp₀/dt (listed
///   inside);
/// * E_work: the work of p₀ on every moving wall, −p₀ dV_b/dt with the
///   weights of the time scheme (row `work on the moving wall`);
/// * dE/dt: the enthalpy and −p₀V.
///
/// The rows only regroup the heat balance in enthalpy, since
/// V dp₀/dt = d(p₀V)/dt + Σ_b W_b, so the balance is that of the heat
/// balance plus the round-off of the space conservation law of the mesh.
/// The open boundaries of the low-Mach form carry enthalpy, so the work
/// of p₀ there is in their enthalpy rows.
fn internal_rows(fl: &mut FirstLaw, a: &Account) {
    fl.internal_energy = true;
    let part = |n: &str| a.value(n, None);
    for t in &a.terms {
        match (t.kind, t.name.as_str(), t.boundary.as_deref()) {
            (TermKind::Part, names::P0_STORAGE, None) => {}
            (TermKind::Part, names::WALL_WORK, Some(bn)) => {
                fl.push(Group::Work, &t.name, Some(bn), t.value)
            }
            (TermKind::Part | TermKind::Internal, ..) => {
                fl.push(Group::Internal, &t.name, t.boundary.as_deref(), t.value)
            }
            (_, names::HEAT_SOURCES, None) => fl.push(
                Group::Source,
                &t.name,
                None,
                t.value - part(names::COMPRESSION),
            ),
            (_, _, Some(bn)) => fl.crossing(&t.name, bn, t.value),
            (_, _, None) => fl.push(Group::Source, &t.name, None, t.value),
        }
    }
    fl.push(Group::Storage, "enthalpy", None, a.storage.unwrap_or(0.0));
    fl.push(
        Group::Storage,
        "pressure, −p₀ V",
        None,
        -part(names::P0_STORAGE),
    );
}

/// The summary of the domain of the all-speed form (step 33, stage AS4):
/// the first law of the conserved total energy Σ V (ρ (h_s + ½|u|²) − p)
/// from the thermal account `a` alone, whose heat sources hold the source
/// of the total energy and its parts
/// ([`crate::scalar::TotalEnergyBalance`]):
///
/// * E_in, E_out: conduction, and the enthalpy and the kinetic energy the
///   flow carries (the work of the pressure on an open boundary is in the
///   enthalpy);
/// * E_source: the heat sources of the case (those of the account less
///   the source of the total energy);
/// * E_work: the work of the pressure on the walls that move with the
///   mesh, and the viscous work on the boundary velocity;
/// * dE/dt: the enthalpy, the kinetic energy and −pV, each with the
///   weights of the time scheme.
///
/// The balance is what the outer iterations left open: the closure of the
/// temperature equation and the total enthalpy of the continuity
/// residuals. Kinetic energy that friction or the scheme takes is heat in
/// the same cell, so the dissipation rows of the kinetic-energy account
/// are inside (listed, not summed). The balance is measured against the
/// largest of the groups, of the storage rows and of the exchange between
/// the parts, Σ |q| V over the cells (also listed inside).
fn total_energy(b: &Balance, a: &Account, kinetic: Option<&Account>, unit: &str) -> FirstLaw {
    let mut fl = FirstLaw::new("domain", "total", unit);
    fl.conservative = true;
    let part = |n: &str| a.value(n, None);
    let parts = [
        names::TOTAL_SOURCE,
        names::TOTAL_PRESSURE,
        names::TOTAL_KINETIC,
        names::TOTAL_LEVELS,
        names::TOTAL_DEPARTURE,
    ];
    for t in &a.terms {
        match (t.kind, t.name.as_str(), t.boundary.as_deref()) {
            (TermKind::Part, n, None) if parts.contains(&n) => {}
            (TermKind::Part, names::WALL_WORK | names::VISCOUS_WORK, Some(bn)) => {
                if t.value != 0.0 {
                    fl.push(Group::Work, &t.name, Some(bn), t.value);
                }
            }
            (TermKind::Part, names::KINETIC_FLOW | names::DEPARTURE_FLOW, Some(bn)) => {
                fl.crossing(&t.name, bn, t.value)
            }
            (TermKind::Part | TermKind::Internal, ..) => {
                fl.push(Group::Internal, &t.name, t.boundary.as_deref(), t.value)
            }
            (_, names::HEAT_SOURCES, None) => fl.push(
                Group::Source,
                &t.name,
                None,
                t.value - part(names::TOTAL_SOURCE),
            ),
            (_, _, Some(bn)) => fl.crossing(&t.name, bn, t.value),
            (_, _, None) => fl.push(Group::Source, &t.name, None, t.value),
        }
    }
    fl.push(
        Group::Storage,
        "enthalpy",
        None,
        a.storage.unwrap_or(0.0) - part(names::TOTAL_LEVELS),
    );
    fl.push(
        Group::Storage,
        "kinetic energy",
        None,
        part(names::TOTAL_KINETIC),
    );
    fl.push(
        Group::Storage,
        "pressure, −p V",
        None,
        -part(names::TOTAL_PRESSURE),
    );
    // a real gas (stage AS4b): the departure of its enthalpy
    let departure = part(names::TOTAL_DEPARTURE);
    if departure != 0.0 {
        fl.push(
            Group::Storage,
            "real-gas enthalpy departure",
            None,
            departure,
        );
    }
    if let Some(k) = kinetic {
        fl.push(
            Group::Internal,
            "viscous dissipation, kinetic to heat",
            None,
            k.value(names::VISCOUS_DISSIPATION, None),
        );
        fl.push(
            Group::Internal,
            "numerical dissipation, kinetic to heat",
            None,
            b.kinetic_energy.numerical_dissipation,
        );
    }
    // the parts of the content are terms of one conservation law: a closed
    // tube with a shock moves 100 W between them and keeps their sum, so
    // the balance is measured against the largest of them as well; and in
    // a sound wave the cells that are compressed and those that expand
    // cancel in each part too (rows of 10⁻⁹ W from cells that exchange
    // 1 W), so also against what the cells exchange, Σ |q| V (listed
    // inside)
    let mut fl = fl.close();
    let largest = fl
        .rows
        .iter()
        .filter(|r| r.group == Group::Storage)
        .fold(fl.scale.max(part(names::TOTAL_EXCHANGE).abs()), |m, r| {
            m.max(r.value.abs())
        });
    if largest > fl.scale {
        fl.scale = largest;
        fl.relative = fl.balance / largest;
    }
    fl
}

/// The region name of the two-phase summary of a spray case.
pub const GAS_LIQUID: &str = "gas + liquid";

/// The first law of the gas and the liquid of a spray together (module
/// documentation): the domain summary with the gas side of the heat
/// exchange moved inside, and the terms of the liquid's enthalpy account
/// (region `parcels`). `None` without a spray or without the energy
/// equation.
pub fn gas_liquid(b: &Balance, unit: &str, viscous_heating: bool) -> Option<FirstLaw> {
    let liquid = b
        .accounts
        .iter()
        .find(|a| a.quantity == names::PARCEL_ENTHALPY && a.region == "parcels")?;
    b.accounts
        .iter()
        .find(|a| a.quantity == names::THERMAL && a.region == "domain")?;
    let d = domain(b, unit, viscous_heating);
    let mut fl = FirstLaw::new(GAS_LIQUID, &d.energy, unit);
    for r in d.rows {
        if r.group == Group::Source && r.name == names::SPRAY_HEAT {
            fl.push(
                Group::Internal,
                "spray heat, into the gas (exchange, cancels)",
                None,
                r.value,
            );
        } else if r.group == Group::Source && r.name == names::FOG_TO_PARCELS {
            fl.push(
                Group::Internal,
                "fog to parcels, out of the gas (exchange, cancels)",
                None,
                r.value,
            );
        } else {
            fl.rows.push(r);
        }
    }
    for t in &liquid.terms {
        if t.pair.is_some() || !t.kind.closes() {
            fl.push(
                Group::Internal,
                &format!("liquid: {} (exchange, cancels)", t.name),
                None,
                t.value,
            );
        } else if t.value >= 0.0 {
            fl.push(Group::In, &format!("liquid {}", t.name), None, t.value);
        } else {
            fl.push(Group::Out, &format!("liquid {}", t.name), None, -t.value);
        }
    }
    fl.push(
        Group::Storage,
        "liquid enthalpy",
        None,
        liquid.storage.unwrap_or(0.0),
    );
    let mut fl = fl.close();
    fl.numerical_dissipation = d.numerical_dissipation;
    Some(fl)
}

/// The summaries of the regions of a conjugate case: one per thermal
/// account of a region (not `domain`, nor the accounts of modules such as
/// a water circuit).
pub fn regions(b: &Balance, unit: &str, regions: &[String]) -> Vec<FirstLaw> {
    b.accounts
        .iter()
        .filter(|a| a.quantity == names::THERMAL && regions.contains(&a.region))
        .map(|a| {
            let mut fl = FirstLaw::new(&a.region, "thermal", unit);
            thermal_rows(&mut fl, a);
            fl.close()
        })
        .collect()
}

/// The domain and the regions (`regions`: the names of the regions of a
/// conjugate case, empty otherwise).
pub fn of(b: &Balance, unit: &str, viscous_heating: bool, regions: &[String]) -> Vec<FirstLaw> {
    let d = domain(b, unit, viscous_heating);
    // a region is measured against the larger of its own and the domain's
    // largest term: an insulating solid that takes a round-off of heat
    // is not an imbalance of 100 %
    let floor = d.scale;
    let mut v = vec![d];
    v.extend(self::regions(b, unit, regions).into_iter().map(|mut f| {
        f.scale = f.scale.max(floor);
        f.relative = if f.scale > 0.0 {
            f.balance / f.scale
        } else {
            0.0
        };
        f
    }));
    v.extend(gas_liquid(b, unit, viscous_heating));
    v
}

/// The header of the extra columns.
pub const CSV_HEAD: &str = "E_in,E_out,E_source,E_work,dE_dt,first_law_balance,first_law_relative,\
                            E_source_reaction,E_source_radiation";

/// The extra columns of a row of `balance.csv`, with a leading comma;
/// empty fields where the row has no thermal account (the intermediate rows
/// of a steady run).
pub fn csv_fields(f: Option<&FirstLaw>) -> String {
    match f {
        Some(f) => format!(
            ",{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
            f.e_in,
            f.e_out,
            f.e_source,
            f.e_work,
            f.storage,
            f.balance,
            f.relative,
            f.e_reaction,
            f.e_radiation
        ),
        None => ",,,,,,,,,".into(),
    }
}

/// What the summary of the all-speed form balances.
const TOTAL_CONSERVATIVE: &str = "total energy, enthalpy + kinetic − p V";

/// What the summary of a closed volume of the low-Mach form balances.
const TOTAL_INTERNAL: &str = "total energy, internal (enthalpy − p₀ V) + kinetic";

/// The log frame of a summary. With `rows` false only the totals and the
/// balance (`[log] detail = "summary"`).
pub fn frame(title: &str, f: &FirstLaw, rows: bool) -> crate::console::Frame {
    use crate::console::sci;
    let what = match f.energy.as_str() {
        "total" if f.conservative => TOTAL_CONSERVATIVE,
        "total" if f.internal_energy => TOTAL_INTERNAL,
        "total" => "total energy, thermal + kinetic",
        "thermal" => "thermal energy",
        _ => "kinetic energy (no energy equation)",
    };
    let mut fr = crate::console::Frame::new(format!("{title}: {} ({what})", f.region)).summary();
    let u = f.unit.as_str();
    let line = |label: &str, v: f64| format!("{label:<58}{:>14} {u}", sci(v, 6));
    let sub = |r: &Row| {
        let name = match &r.boundary {
            Some(b) => format!("  {b} {}", r.name),
            None => format!("  {}", r.name),
        };
        let name = if name.chars().count() > 56 {
            let s: String = name.chars().take(55).collect();
            format!("{s}…")
        } else {
            name
        };
        format!("{name:<58}{:>14} {u}", sci(r.value, 6))
    };
    let groups = [
        (Group::In, "E_in      through the boundaries", f.e_in),
        (Group::Out, "E_out     through the boundaries", f.e_out),
        (Group::Source, "E_source  volume sources", f.e_source),
        (Group::Work, "E_work    work on the fluid", f.e_work),
        (Group::Storage, "dE/dt     change of the content", f.storage),
    ];
    for (g, label, total) in groups {
        if g == Group::Work && f.energy == "thermal" {
            continue;
        }
        fr.push_text(line(label, total));
        if rows {
            for r in f.rows.iter().filter(|r| r.group == g && f.shown(r)) {
                fr.push_text(sub(r));
            }
        }
    }
    fr.push_rule();
    fr.push_text(line(
        "Balance = E_in − E_out + E_source + E_work − dE/dt",
        f.balance,
    ));
    fr.push_text(format!(
        "{:<58}{:>14}",
        "relative imbalance",
        sci(f.relative, 3)
    ));
    if rows {
        let inside: Vec<&Row> = f
            .rows
            .iter()
            .filter(|r| r.group == Group::Internal && f.shown(r))
            .collect();
        if !inside.is_empty() {
            fr.push_rule();
            fr.push_text("Inside (listed, not summed)".to_string());
            for r in inside {
                fr.push_text(sub(r));
            }
        }
    }
    fr
}

/// The summaries in the report (`flow.md`): one table per region, the
/// totals and their rows, the internal rows last.
pub fn markdown(fs: &[FirstLaw]) -> String {
    let mut o = String::new();
    for f in fs {
        let u = f.unit.as_str();
        let what = match f.energy.as_str() {
            "total" if f.conservative => TOTAL_CONSERVATIVE,
            "total" if f.internal_energy => TOTAL_INTERNAL,
            "total" => "total energy, thermal + kinetic",
            "thermal" => "thermal energy",
            _ => "kinetic energy",
        };
        o.push_str(&format!(
            "\nFirst law, {} ({what}): Balance = E_in − E_out + E_source + E_work − dE/dt\n\n\
             | Term | Value |\n|---|---|\n",
            f.region
        ));
        let groups = [
            (Group::In, "E_in", f.e_in),
            (Group::Out, "E_out", f.e_out),
            (Group::Source, "E_source", f.e_source),
            (Group::Work, "E_work", f.e_work),
            (Group::Storage, "dE/dt", f.storage),
        ];
        for (g, label, total) in groups {
            if g == Group::Work && f.energy == "thermal" {
                continue;
            }
            o.push_str(&format!("| **{label}** | {total:+.6e} {u} |\n"));
            for r in f.rows.iter().filter(|r| r.group == g && f.shown(r)) {
                o.push_str(&format!("| {} | {:+.6e} {u} |\n", row_name(r), r.value));
            }
        }
        o.push_str(&format!("| **Balance** | {:+.6e} {u} |\n", f.balance));
        o.push_str(&format!("| relative (-) | {:+.3e} |\n", f.relative));
        for r in f
            .rows
            .iter()
            .filter(|r| r.group == Group::Internal && f.shown(r))
        {
            o.push_str(&format!(
                "| inside, not summed: {} | {:+.6e} {u} |\n",
                row_name(r),
                r.value
            ));
        }
    }
    o
}

fn row_name(r: &Row) -> String {
    match &r.boundary {
        Some(b) => format!("{b} {}", r.name),
        None => r.name.clone(),
    }
}

/// BAL004: a first-law summary whose relative imbalance exceeds
/// `tolerance` (`[balance] tolerance_energy`).
pub fn findings(fs: &[FirstLaw], tolerance: f64, what: &str) -> Vec<crate::diag::Diagnostic> {
    fs.iter()
        .filter(|f| {
            f.energy != "kinetic"
                && f.scale > 0.0
                && ((f.balance - f.numerical_dissipation) / f.scale).abs() > tolerance
        })
        .map(|f| {
            crate::diag::Diagnostic::new(
                crate::diag::BAL_FIRST_LAW,
                format!(
                    "the first-law balance of {} ({}, {what}) is {:.3e} {} ({:.2e} of its largest \
                     term), above [balance] tolerance_energy {:.1e}: see the first-law block of the \
                     log for its terms",
                    f.region, f.energy, f.balance, f.unit, f.relative, tolerance
                ),
            )
            .key("balance.tolerance_energy")
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::balance::Term;

    fn account(q: &str, region: &str, terms: Vec<Term>, storage: f64) -> Account {
        let mut a = Account::new(q, "J");
        a.region = region.into();
        a.terms = terms;
        a.storage = Some(storage);
        a
    }

    #[test]
    fn domain_groups_and_closes_the_terms() {
        let th = account(
            names::THERMAL,
            "domain",
            vec![
                Term::boundary("convected enthalpy", "inlet", 100.0),
                Term::boundary("convected enthalpy", "outlet", -80.0),
                Term::boundary("conduction", "wall", -25.0),
                Term::volume("heat sources", TermKind::Source, 5.0),
                Term::volume("interface into fluid", TermKind::Internal, 7.0),
                Term::volume("interface into wall", TermKind::Internal, -7.0),
            ],
            0.0,
        );
        let ke = account(
            names::KINETIC,
            "domain",
            vec![
                Term::boundary(names::CONVECTED, "inlet", 1.0),
                Term::boundary(names::CONVECTED, "outlet", -1.0),
                Term::boundary(names::PRESSURE_WORK, "inlet", 0.5),
                Term::volume(names::VISCOUS_DISSIPATION, TermKind::Dissipation, -0.5),
            ],
            0.0,
        );
        let b = Balance {
            accounts: vec![th, ke],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert_eq!(f.energy, "total");
        assert_eq!(f.e_in, 101.0);
        assert_eq!(f.e_out, 106.0);
        assert_eq!(f.e_source, 4.5);
        assert_eq!(f.e_work, 0.5);
        assert_eq!(f.balance, 0.0);
        // the interfaces are listed, not summed
        assert_eq!(
            f.rows
                .iter()
                .filter(|r| r.group == Group::Internal && r.name.starts_with("interface"))
                .count(),
            2
        );
        let fr = frame("Energy balance", &f, true);
        assert!(!fr.is_empty());
    }

    /// The all-speed form (step 33, stage AS4): a closed cylinder whose
    /// piston does 12 W on the gas. The source of the total energy in the
    /// temperature equation is d(pV)/dt + wall work − dK/dt + the
    /// time-level terms = 3 + 12 − 0.5 + 0.25 = 14.75 W, which the heat
    /// balance stores. Read as the first law of Σ V (ρ (h + K) − p): the
    /// work of the wall is the change of enthalpy + kinetic energy − pV.
    /// A real gas (step 33, stage AS4b): the departure of its enthalpy
    /// from the ideal gas is stored in the domain and carried through the
    /// boundaries; the first law of the total energy lists both, and the
    /// heat balance in h_s(T) closes with them.
    #[test]
    fn total_energy_lists_the_real_gas_departure() {
        use crate::scalar::{TotalEnergyBalance, TotalEnergyBoundary};
        // source = −departure_storage + Σ departure_flow = −2 + 3
        let mut e = crate::scalar::EnergyBalance {
            source: 1.0,
            total_energy: Some(TotalEnergyBalance {
                source: 1.0,
                exchange: 1.0,
                departure_storage: 2.0,
                boundaries: vec![TotalEnergyBoundary {
                    boundary: "inlet".into(),
                    departure_flow: 3.0,
                    ..Default::default()
                }],
                ..Default::default()
            }),
            ..Default::default()
        };
        e.storage = Some(1.0);
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert!(f.conservative);
        assert_eq!(f.storage, 3.0);
        assert_eq!(f.e_in, 3.0);
        assert_eq!(f.balance, 0.0);
        let row = |n: &str| f.rows.iter().find(|r| r.name == n).unwrap();
        assert_eq!(row("real-gas enthalpy departure").value, 2.0);
        assert_eq!(row("enthalpy").value, 1.0);
        let flow = row(names::DEPARTURE_FLOW);
        assert_eq!(flow.boundary.as_deref(), Some("inlet"));
        assert_eq!(flow.value, 3.0);
    }

    /// A closed volume of the low-Mach form compressed by a piston: the
    /// heat sources hold V dp₀/dt = 35 W; 2 W of them are a heater. The
    /// work of p₀ on the piston, 10 W, and d(p₀V)/dt = 25 W make up the
    /// 33 W of pressure work, so the summary of the internal energy has
    /// the heater as E_source, the piston as E_work and U = H − p₀V as
    /// the content, and closes as the heat balance does.
    #[test]
    fn closed_low_mach_volume_lists_the_work_on_the_piston() {
        use crate::scalar::{CompressionWork, WallWork};
        let mut e = crate::scalar::EnergyBalance {
            source: 35.0,
            compression: Some(CompressionWork {
                power: 33.0,
                pressure_storage: 25.0,
                boundaries: vec![WallWork {
                    boundary: "piston".into(),
                    work: 8.0,
                }],
            }),
            ..Default::default()
        };
        e.storage = Some(35.0);
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert!(f.internal_energy && !f.conservative);
        assert_eq!(f.energy, "total");
        assert_eq!((f.e_in, f.e_out), (0.0, 0.0));
        assert_eq!(f.e_source, 2.0);
        assert_eq!(f.e_work, 8.0);
        assert_eq!(f.storage, 10.0);
        assert_eq!(f.balance, 0.0);
        let row = |n: &str| f.rows.iter().find(|r| r.name == n).unwrap();
        let work = row(names::WALL_WORK);
        assert_eq!(work.group, Group::Work);
        assert_eq!(work.boundary.as_deref(), Some("piston"));
        assert_eq!(row("enthalpy").value, 35.0);
        assert_eq!(row("pressure, −p₀ V").value, -25.0);
        assert_eq!(row(names::COMPRESSION).group, Group::Internal);
        // measured against the largest row of the content
        assert_eq!(f.scale, 35.0);
        assert!(markdown(std::slice::from_ref(&f)).contains(TOTAL_INTERNAL));
        // without the parts the summary stays that of the enthalpy
        e.compression = None;
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert!(!f.internal_energy);
        assert_eq!((f.e_source, f.e_work, f.storage), (35.0, 0.0, 35.0));
    }

    #[test]
    fn total_energy_lists_the_work_on_the_moving_wall() {
        use crate::scalar::{TotalEnergyBalance, TotalEnergyBoundary};
        let mut e = crate::scalar::EnergyBalance {
            source: 14.75,
            total_energy: Some(TotalEnergyBalance {
                source: 14.75,
                exchange: 14.75,
                pressure_storage: 3.0,
                kinetic_storage: 0.5,
                enthalpy_levels: 0.25,
                departure_storage: 0.0,
                boundaries: vec![TotalEnergyBoundary {
                    boundary: "piston".into(),
                    wall_work: 12.0,
                    ..Default::default()
                }],
            }),
            ..Default::default()
        };
        e.storage = Some(14.75);
        let th = crate::balance::thermal_account(&e, &[]);
        let b = Balance {
            accounts: vec![th],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert!(f.conservative);
        assert_eq!(f.energy, "total");
        assert_eq!((f.e_in, f.e_out, f.e_source), (0.0, 0.0, 0.0));
        assert_eq!(f.e_work, 12.0);
        assert_eq!(f.storage, 12.0);
        assert_eq!(f.balance, 0.0);
        let row = |n: &str| f.rows.iter().find(|r| r.name == n).unwrap();
        let work = row(names::WALL_WORK);
        assert_eq!(work.group, Group::Work);
        assert_eq!(work.boundary.as_deref(), Some("piston"));
        assert_eq!(row("enthalpy").value, 14.5);
        assert_eq!(row("kinetic energy").value, 0.5);
        assert_eq!(row("pressure, −p V").value, -3.0);
        // the heat source of the case is what the account holds above the
        // source of the total energy: none here
        assert_eq!(row(names::HEAT_SOURCES).value, 0.0);
        // a closed tube with a shock: nothing crosses, the parts of the
        // content move 94 W between them; the balance is measured against
        // the largest of them
        let mut e = crate::scalar::EnergyBalance {
            source: -94.0,
            total_energy: Some(TotalEnergyBalance {
                source: -94.0,
                pressure_storage: -40.0,
                kinetic_storage: 54.0,
                ..Default::default()
            }),
            ..Default::default()
        };
        e.storage = Some(-94.0 + 9e-8);
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert_eq!((f.e_in, f.e_out, f.e_work), (0.0, 0.0, 0.0));
        assert!((f.storage - 9e-8).abs() < 1e-12, "{}", f.storage);
        assert!(f.relative.abs() < 1e-8, "{}", f.relative);
        assert!(findings(std::slice::from_ref(&f), 1e-2, "last step").is_empty());
        assert!(markdown(std::slice::from_ref(&f)).contains(TOTAL_CONSERVATIVE));
        // a weak sound pulse in a closed tube: the cells exchange 1 W, and
        // those that are compressed cancel with those that expand in every
        // part (rows of 10⁻⁹ W); what the outer iterations left, 6·10⁻¹¹ W,
        // is measured against the exchange, not against the rows
        let mut e = crate::scalar::EnergyBalance {
            source: 1.16e-9,
            total_energy: Some(TotalEnergyBalance {
                source: 1.16e-9,
                exchange: 1.0,
                pressure_storage: 6.4e-10,
                kinetic_storage: -5.2e-10,
                ..Default::default()
            }),
            ..Default::default()
        };
        e.storage = Some(1.16e-9 + 6e-11);
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert!((f.balance + 6e-11).abs() < 1e-15, "{}", f.balance);
        assert!((f.relative + 6e-11).abs() < 1e-15, "{}", f.relative);
        assert!(findings(std::slice::from_ref(&f), 1e-2, "last step").is_empty());
        let row = f
            .rows
            .iter()
            .find(|r| r.name == names::TOTAL_EXCHANGE)
            .unwrap();
        assert_eq!((row.group, row.value), (Group::Internal, 1.0));
        // without the exchange the same rows are a finding: the scale is
        // what protects the check, not a wider tolerance
        let mut e2 = e.clone();
        e2.total_energy.as_mut().unwrap().exchange = 0.0;
        let b = Balance {
            accounts: vec![crate::balance::thermal_account(&e2, &[])],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        assert_eq!(
            findings(std::slice::from_ref(&f), 1e-2, "last step").len(),
            1
        );
    }

    #[test]
    fn reaction_heat_and_radiation_are_rows_of_their_own() {
        let mut e = crate::scalar::EnergyBalance {
            source: 30.0,
            reaction: Some(25.0),
            radiation: Some(-4.0),
            ..Default::default()
        };
        e.storage = Some(0.0);
        let th = crate::balance::thermal_account(&e, &[]);
        let b = Balance {
            accounts: vec![th],
            ..Default::default()
        };
        let f = domain(&b, "W", false);
        let row = |n: &str| f.rows.iter().find(|r| r.name == n).unwrap().value;
        // the heat sources without the reactions, the reactions on their own
        assert_eq!(row(names::HEAT_SOURCES), 5.0);
        assert_eq!(row(names::REACTION_HEAT), 25.0);
        assert_eq!(f.e_reaction, 25.0);
        assert_eq!(f.e_radiation, -4.0);
        assert_eq!(f.e_source, 26.0);
        assert!(
            csv_fields(Some(&f)).ends_with(",2.5e1,-4e0"),
            "{}",
            csv_fields(Some(&f))
        );
        assert_eq!(
            CSV_HEAD.split(',').count() + 1,
            csv_fields(Some(&f)).split(',').count()
        );
        assert_eq!(
            csv_fields(None).split(',').count(),
            csv_fields(Some(&f)).split(',').count()
        );
        // without reactions: no row, and the sources stay as they are
        e.reaction = None;
        let th = crate::balance::thermal_account(&e, &[]);
        assert!(!th.terms.iter().any(|t| t.name == names::REACTION_HEAT));
        let src = th
            .terms
            .iter()
            .find(|t| t.name == names::HEAT_SOURCES)
            .unwrap();
        assert_eq!(src.value, 30.0);
    }

    #[test]
    fn regions_close_with_their_interfaces() {
        let fluid = account(
            names::THERMAL,
            "fluid",
            vec![
                Term::boundary("convected enthalpy", "inlet", 10.0),
                Term::boundary("convected enthalpy", "outlet", -14.0),
                {
                    let mut t =
                        Term::boundary("interface heat", "interface-wall", 4.0).paired(3001);
                    t.kind = TermKind::Exchange;
                    t
                },
            ],
            0.0,
        );
        let wall = account(
            names::THERMAL,
            "wall",
            vec![Term::boundary("conduction", "ymin", 4.0), {
                let mut t = Term::boundary("interface heat", "interface-wall", -4.0).paired(3001);
                t.kind = TermKind::Exchange;
                t
            }],
            0.0,
        );
        let b = Balance {
            accounts: vec![fluid, wall],
            ..Default::default()
        };
        let r = regions(&b, "W", &["fluid".into(), "wall".into()]);
        assert_eq!(r.len(), 2);
        assert_eq!(r[0].e_in, 14.0);
        assert_eq!(r[0].balance, 0.0);
        assert_eq!(r[1].e_out, 4.0);
        assert_eq!(r[1].balance, 0.0);
    }

    #[test]
    fn gas_and_liquid_of_a_spray_close_together() {
        // a duct with a spray that evaporates: the gas receives 30 W of
        // heat from the liquid (in the liquid's reference) and 4 W of
        // reference change with the vapour; the liquid enters with 50 W,
        // leaves with 10 W, gives 30 W to the gas and stores 10 W
        let th = account(
            names::THERMAL,
            "domain",
            vec![
                Term::boundary("convected enthalpy", "inlet", 100.0),
                Term::boundary("convected enthalpy", "outlet", -134.0),
                Term::volume(names::SPRAY_HEAT, TermKind::Exchange, 30.0).paired(2804),
                Term::volume("spray vapour enthalpy", TermKind::Source, 4.0),
                Term::volume(names::SPRAY_LATENT, TermKind::Internal, 25.0),
            ],
            0.0,
        );
        let liquid = account(
            names::PARCEL_ENTHALPY,
            "parcels",
            vec![
                Term::volume("injected", TermKind::Source, 50.0),
                Term::volume("left the flow", TermKind::Source, -10.0),
                Term::volume("from the gas", TermKind::Exchange, -30.0).paired(2804),
            ],
            10.0,
        );
        let b = Balance {
            accounts: vec![th, liquid],
            ..Default::default()
        };
        let fs = of(&b, "W", false, &[]);
        assert_eq!(fs.len(), 2);
        let g = &fs[1];
        assert_eq!(g.region, GAS_LIQUID);
        assert_eq!(g.e_in, 150.0);
        assert_eq!(g.e_out, 144.0);
        assert_eq!(g.e_source, 4.0);
        assert_eq!(g.storage, 10.0);
        assert_eq!(g.balance, 0.0);
        // the exchange and the latent heat are listed inside
        let inside: Vec<&str> = g
            .rows
            .iter()
            .filter(|r| r.group == Group::Internal)
            .map(|r| r.name.as_str())
            .collect();
        assert_eq!(inside.len(), 3, "{inside:?}");
        assert!(inside.contains(&names::SPRAY_LATENT));
        // without the liquid's account: no two-phase summary
        let only_gas = Balance {
            accounts: vec![b.accounts[0].clone()],
            ..Default::default()
        };
        assert!(gas_liquid(&only_gas, "W", false).is_none());
    }

    #[test]
    fn a_nearly_adiabatic_region_is_measured_against_the_domain() {
        let domain = account(
            names::THERMAL,
            "domain",
            vec![
                Term::boundary("convected enthalpy", "inlet", 100.0),
                Term::boundary("convected enthalpy", "outlet", -100.0),
            ],
            0.0,
        );
        // a round-off of heat into an insulating shell
        let shell = account(
            names::THERMAL,
            "shell",
            vec![Term::boundary("interface heat", "interface-shell", 1e-9)],
            0.0,
        );
        let b = Balance {
            accounts: vec![domain, shell],
            ..Default::default()
        };
        let fs = of(&b, "W", false, &["shell".into()]);
        assert_eq!(fs.len(), 2);
        assert_eq!(fs[1].balance, 1e-9);
        assert!((fs[1].relative - 1e-11).abs() < 1e-24);
        assert!(findings(&fs, 1e-2, "final state").is_empty());
        let md = markdown(&fs);
        assert!(md.contains("First law, domain") && md.contains("First law, shell"));
    }

    #[test]
    fn steps_sum_into_a_run_that_closes() {
        let step = |q: f64, stored: f64| {
            vec![account(
                names::THERMAL,
                "domain",
                vec![
                    Term::boundary("conduction", "heater", q),
                    Term::boundary("convected enthalpy", "outlet", stored - q),
                ],
                stored,
            )]
        };
        let mut run = crate::balance::AccountSum::default();
        run.add(&step(10.0, 4.0), 2.0);
        run.add(&step(12.0, 2.0), 3.0);
        let a = &run.accounts()[0];
        assert_eq!(a.storage, Some(14.0));
        assert_eq!(a.terms[0].value, 56.0);
        assert_eq!(a.terms[1].value, -42.0);
        assert_eq!(run.duration, 5.0);
        let b = Balance {
            accounts: run.accounts().to_vec(),
            ..Default::default()
        };
        let f = domain(&b, "J", false);
        assert_eq!(f.balance, 0.0);
        assert_eq!(f.storage, 14.0);
    }
}
