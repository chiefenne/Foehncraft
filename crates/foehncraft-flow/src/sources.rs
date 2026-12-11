//! Generic conservative volume sources, `[[sources]]` (step 35, BFB-4a).
//!
//! A source puts mass, species, momentum and heat into a set of cells of
//! the fluid: the bed of a furnace that releases its gas into the
//! freeboard, an injector seen from far away, a sink that draws gas off,
//! a tube bank that takes heat. Each `[[sources]]` table has a name, the
//! cells it acts on (a cell zone of the mesh, a box of cell centroids, or
//! all fluid cells, each weighted by its volume times an optional
//! `profile` of x, y, z) and any of four parts:
//!
//! * **mass** (kg/s over the cells; positive in, negative out). Mass put
//!   in carries what the table says: the enthalpy of its `temperature`
//!   and `composition`, h_s(T, Y) (the sensible enthalpy; its chemical
//!   enthalpy Σ Y_i h°_f,i is released only when it reacts, so no heat of
//!   reaction is counted twice), the momentum of its `velocity` (at rest
//!   by default) and the values of the passive `scalars` (0 by default).
//!   Mass taken out leaves at the state of its cell.
//! * **power** (W): heat, and a linear exchange `conductance` (W/K) with
//!   an `ambient` temperature, q = G (T_amb − T), implicit in T.
//! * **force** (N): momentum, and a linear `drag` (kg/s), −β u, implicit.
//!
//! In the equations, which are in the non-conservative form for the
//! scalars and the energy (D116, D150) and in the conservative form for
//! the momentum, the mass source S_m goes into the continuity (the
//! pressure equation, as the vapour of an evaporating spray), each species
//! and scalar gets S_m (φ_s − φ) where mass comes in (the dilution
//! implicit) and nothing where it leaves, the energy rows get
//! S_m (h_s(T_s, Y_s) − h_s(T, Y)) with the slope S_m c_p on the diagonal,
//! and the momentum rows S_m u_s (in) or S_m u (out, on the diagonal).
//! The ledger books each part as a `volume sources` row of the mass, the
//! species, the element, the kinetic and the thermal accounts, so that
//! every account closes to the accuracy of the solve: the thermal row is
//! the enthalpy the mass brings or takes, Σ S_m h_s, plus the heat.
//!
//! Not in this version (named in the refusals, SRC003): solid regions
//! (conjugate cases), several ranks, the volume-of-fluid and two-fluid
//! models, the all-speed form, the coupled solver, mesh motion. The
//! injected mass takes the turbulence of its cell (no k and ε of its own).

use crate::diag::{self, Diagnostic};
use crate::expr::{self, Scalar, Value, Vars};
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;

/// The name of the rows of the volume sources in the ledger.
pub const LEDGER_ROW: &str = "volume sources";

/// A box of cell centroids.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BoxSection {
    /// Lower corner (m; z is ignored in 2D).
    pub lower: [f64; 3],
    /// Upper corner (m; z is ignored in 2D).
    pub upper: [f64; 3],
}

/// `[[sources]]`: one generic conservative volume source (module
/// documentation).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SourceSection {
    /// The name, unique among the sources (the report and the ledger).
    pub name: String,
    /// A cell zone of the mesh (default: every fluid cell).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub zone: Option<String>,
    /// The cells whose centroid lies in this box (with `zone`: those of the
    /// zone in the box).
    #[serde(default, rename = "box", skip_serializing_if = "Option::is_none")]
    pub cells: Option<BoxSection>,
    /// The weight of a cell besides its volume: a number or an expression
    /// of x, y, z, ≥ 0 (default 1: the source spread evenly by volume).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub profile: Option<Scalar>,
    /// The mass (kg/s) over the cells: positive into the fluid, negative
    /// out of it; a number or, in a transient case, an expression of t.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass: Option<Scalar>,
    /// The temperature of the mass put in (K): it brings h_s(T, Y). Needed
    /// with the energy equation.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The composition of the mass put in (mass or mole fractions; the
    /// closure species may be left out). Needed with species.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub composition: Option<crate::species::Composition>,
    /// The velocity of the mass put in (m/s; default at rest).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<[f64; 3]>,
    /// The values of passive scalars in the mass put in (default 0).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub scalars: BTreeMap<String, f64>,
    /// Heat (W) over the cells: a number or, in a transient case, an
    /// expression of t.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power: Option<Scalar>,
    /// A heat exchange G (T_amb − T) with the `ambient` temperature: G in
    /// W/K over the cells, ≥ 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductance: Option<f64>,
    /// The ambient temperature of the `conductance` (K).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ambient: Option<f64>,
    /// A force (N) over the cells.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub force: Option<[f64; 3]>,
    /// A linear drag −β u, β in kg/s over the cells, ≥ 0.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drag: Option<f64>,
}

impl SourceSection {
    fn has_mass(&self) -> bool {
        self.mass.is_some()
    }
}

/// The error of a source table.
fn bad(code: &'static str, key: String, msg: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, msg).key(key))
}

/// What the run refuses with volume sources (SRC003), if anything.
fn refused(case: &crate::case::FlowCase) -> Option<&'static str> {
    if !case.regions.is_empty() {
        return Some("regions (conjugate heat transfer, several fluids, porous regions)");
    }
    if case.run.ranks.iter().any(|&r| r > 1) {
        return Some("several ranks ([run] ranks)");
    }
    if !case.vof.is_empty() {
        return Some("the volume-of-fluid model ([vof])");
    }
    if !case.two_fluid.is_empty() {
        return Some("the two-fluid model ([two_fluid])");
    }
    if crate::compressible::wanted(case) {
        return Some("the all-speed form ([energy] density = \"compressible\")");
    }
    if case.solver.algorithm(case.time.is_some()) == crate::simplec::Algorithm::Coupled {
        return Some("the coupled solver");
    }
    if case.mesh_motion.is_some() || case.engine.is_some() {
        return Some("mesh motion");
    }
    if case.fluid_view.is_some() {
        return Some("a fluid view of a conjugate case");
    }
    None
}

/// Checks the `[[sources]]` tables of a case without its mesh.
pub fn validate(case: &crate::case::FlowCase) -> Result<()> {
    if case.sources.is_empty() {
        return Ok(());
    }
    if let Some(what) = refused(case) {
        return Err(bad(
            diag::SOURCE_UNSUPPORTED,
            "sources".into(),
            format!("[[sources]] do not run with {what} in this version (step 35, BFB-4a)"),
        ));
    }
    let env = case.env()?;
    let transient = case.time.is_some();
    let time = if transient { Vars::T } else { Vars::NONE };
    let energy = case.energy.is_some();
    let species = match &case.species {
        Some(s) => Some(crate::species::Resolved::of(s)?),
        None => None,
    };
    let mut names = Vec::new();
    for (i, s) in case.sources.iter().enumerate() {
        let key = format!("sources[{i}]");
        let ok_name = !s.name.is_empty()
            && s.name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || " _-".contains(c));
        if !ok_name || names.contains(&s.name) {
            return Err(bad(
                diag::SOURCE_PLACE,
                format!("{key}.name"),
                format!(
                    "[[sources]] name `{}` must be unique and made of letters, digits, spaces, \
                     `_` and `-`",
                    s.name
                ),
            ));
        }
        names.push(s.name.clone());
        let name = &s.name;
        if let Some(b) = &s.cells
            && (0..3).any(|k| {
                b.lower[k]
                    .partial_cmp(&b.upper[k])
                    .is_none_or(|o| o.is_gt())
            })
        {
            return Err(bad(
                diag::SOURCE_PLACE,
                format!("{key}.box"),
                format!("[[sources]] `{name}`: the box needs lower ≤ upper"),
            ));
        }
        if let Some(p) = &s.profile {
            expr::value(p, &env, Vars::SPACE, &format!("{key}.profile"))?;
        }
        let parts = s.has_mass()
            || s.power.is_some()
            || s.conductance.is_some()
            || s.force.is_some()
            || s.drag.is_some();
        if !parts {
            return Err(bad(
                diag::SOURCE_PART,
                key,
                format!(
                    "[[sources]] `{name}` has nothing to put in: give `mass`, `power`, \
                     `conductance`, `force` or `drag`"
                ),
            ));
        }
        // the mass part
        let mass = match &s.mass {
            Some(m) => Some(expr::value(m, &env, time, &format!("{key}.mass"))?),
            None => None,
        };
        let inflow = mass
            .as_ref()
            .and_then(Value::constant)
            .is_none_or(|m| m > 0.0);
        let carried = s.temperature.is_some()
            || s.composition.is_some()
            || s.velocity.is_some()
            || !s.scalars.is_empty();
        if mass.is_none() && carried {
            return Err(bad(
                diag::SOURCE_PART,
                key,
                format!(
                    "[[sources]] `{name}`: `temperature`, `composition`, `velocity` and \
                     `scalars` describe the mass put in; give `mass`"
                ),
            ));
        }
        if let Some(m) = mass.as_ref().and_then(Value::constant)
            && !(m.is_finite() && m != 0.0)
        {
            return Err(bad(
                diag::SOURCE_PART,
                format!("{key}.mass"),
                format!("[[sources]] `{name}`: mass must be a finite number other than 0"),
            ));
        }
        if mass.is_some() && !inflow && carried {
            return Err(bad(
                diag::SOURCE_PART,
                key,
                format!(
                    "[[sources]] `{name}`: a negative mass leaves at the state of its cells; \
                     leave out `temperature`, `composition`, `velocity` and `scalars`"
                ),
            ));
        }
        if let Some(t) = s.temperature {
            if !energy {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.temperature"),
                    format!("[[sources]] `{name}`: `temperature` needs the energy equation"),
                ));
            }
            if !(t > 0.0 && t.is_finite()) {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.temperature"),
                    format!("[[sources]] `{name}`: temperature must be > 0 K"),
                ));
            }
        } else if energy && mass.is_some() && inflow {
            return Err(bad(
                diag::SOURCE_PART,
                format!("{key}.temperature"),
                format!(
                    "[[sources]] `{name}`: mass put in needs the `temperature` of the \
                     enthalpy it brings"
                ),
            ));
        }
        match (&species, &s.composition) {
            (None, Some(_)) => {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.composition"),
                    format!("[[sources]] `{name}`: `composition` needs [species]"),
                ));
            }
            (Some(_), Some(c)) if c.convective_only => {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.composition.convective_only"),
                    format!(
                        "[[sources]] `{name}`: convective_only belongs to \
                         [boundary.<name>.species] of an inlet"
                    ),
                ));
            }
            (Some(r), Some(c)) => {
                for y in r.mass_fractions(c, &format!("{key}.composition"))? {
                    if y.number().is_none() {
                        return Err(bad(
                            diag::SOURCE_PART,
                            format!("{key}.composition"),
                            format!(
                                "[[sources]] `{name}`: the composition takes numbers, not \
                                 expressions"
                            ),
                        ));
                    }
                }
            }
            (Some(_), None) if mass.is_some() && inflow => {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.composition"),
                    format!("[[sources]] `{name}`: mass put in needs its `composition`"),
                ));
            }
            _ => {}
        }
        if let Some(v) = s.velocity
            && v.iter().any(|x| !x.is_finite())
        {
            return Err(bad(
                diag::SOURCE_PART,
                format!("{key}.velocity"),
                format!("[[sources]] `{name}`: velocity must be finite"),
            ));
        }
        for (k, v) in &s.scalars {
            if !case.scalars.contains_key(k) || !v.is_finite() {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.scalars.{k}"),
                    format!(
                        "[[sources]] `{name}`: `{k}` is not a passive scalar of the case or its \
                         value is not finite"
                    ),
                ));
            }
        }
        // heat
        if (s.power.is_some() || s.conductance.is_some()) && !energy {
            return Err(bad(
                diag::SOURCE_PART,
                key,
                format!("[[sources]] `{name}`: `power` and `conductance` need the energy equation"),
            ));
        }
        if let Some(p) = &s.power {
            expr::value(p, &env, time, &format!("{key}.power"))?;
        }
        match (s.conductance, s.ambient) {
            (Some(g), Some(t)) if g >= 0.0 && g.is_finite() && t > 0.0 && t.is_finite() => {}
            (None, None) => {}
            _ => {
                return Err(bad(
                    diag::SOURCE_PART,
                    format!("{key}.conductance"),
                    format!(
                        "[[sources]] `{name}`: give `conductance` (W/K, ≥ 0) and `ambient` (K, \
                         > 0) together"
                    ),
                ));
            }
        }
        // momentum
        if let Some(f) = s.force
            && f.iter().any(|x| !x.is_finite())
        {
            return Err(bad(
                diag::SOURCE_PART,
                format!("{key}.force"),
                format!("[[sources]] `{name}`: force must be finite"),
            ));
        }
        if let Some(b) = s.drag
            && !(b >= 0.0 && b.is_finite())
        {
            return Err(bad(
                diag::SOURCE_PART,
                format!("{key}.drag"),
                format!("[[sources]] `{name}`: drag must be ≥ 0 (kg/s)"),
            ));
        }
    }
    Ok(())
}

/// One source on the mesh.
#[derive(Debug, Clone)]
struct Compiled {
    name: String,
    /// The cells, ascending, and the share of each (Σ = 1).
    cells: Vec<u32>,
    share: Vec<f64>,
    /// The volume of the cells (m³).
    volume: f64,
    mass: Option<Value>,
    power: Option<Value>,
    conductance: f64,
    force: [f64; 3],
    drag: f64,
}

/// What the mass put in by one source carries.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Carried {
    /// The source's name.
    pub name: String,
    /// Its temperature (K), with the energy equation.
    pub temperature: Option<f64>,
    /// The mass fractions of every species (closure last); empty without
    /// species.
    pub y: Vec<f64>,
    /// Its velocity (m/s).
    pub velocity: [f64; 3],
    /// The value of each scalar field it brings, by field name (species
    /// `Y_<name>` and passive scalars; the rest 0).
    pub fields: BTreeMap<String, f64>,
    /// The ambient temperature of the heat exchange (K).
    pub ambient: f64,
}

/// One cell of one source at a time.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Row {
    /// The cell.
    pub cell: u32,
    /// The source (index into [`Sources::carried`]).
    pub source: u32,
    /// The mass (kg/s; positive in).
    pub mass: f64,
    /// The heat (W).
    pub power: f64,
    /// The conductance of the heat exchange (W/K).
    pub conductance: f64,
    /// The force (N).
    pub force: [f64; 3],
    /// The drag coefficient (kg/s).
    pub drag: f64,
}

/// The volume sources of a flow: the compiled tables and their rows at the
/// time last set.
#[derive(Debug, Clone, Default)]
pub struct Sources {
    list: Vec<Compiled>,
    /// What the mass of each source carries, in the order of the tables.
    pub carried: Vec<Carried>,
    /// The rows at the time last set, in table order, cells ascending in
    /// each.
    pub rows: Vec<Row>,
    /// The time of the rows (s).
    pub time: f64,
    /// Whether a value depends on t.
    timed: bool,
}

/// The momentum and the mass per cell for the balances of the flow
/// (`Physics::volume`): per cell (cell, S_m, E, β), the source of the
/// momentum E − β u (N).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CellRows {
    /// (cell, S_m in kg/s, E in N, β in kg/s), cells ascending.
    pub rows: Vec<(u32, f64, [f64; 3], f64)>,
}

impl CellRows {
    /// The net mass (kg/s).
    pub fn mass(&self) -> f64 {
        self.rows.iter().map(|r| r.1).exact_sum()
    }

    /// The power of the momentum sources on the kinetic energy with the
    /// cell velocities `u` (W): Σ u·(E − β u) − ½ |u|² S_m, the change of
    /// ½ ρ|u|² the sources make in the conservative momentum equation.
    pub fn kinetic(&self, u: &dyn Fn(usize) -> [f64; 3]) -> f64 {
        self.rows
            .iter()
            .map(|&(c, m, e, b)| {
                let v = u(c as usize);
                let uu = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
                (0..3).map(|i| v[i] * (e[i] - b * v[i])).sum::<f64>() - 0.5 * uu * m
            })
            .exact_sum()
    }
}

impl Sources {
    /// Compiles the sources of `case` on its mesh.
    pub fn new(case: &crate::case::FlowCase, mesh: &Mesh, geo: &Geometry) -> Result<Option<Self>> {
        if case.sources.is_empty() {
            return Ok(None);
        }
        validate(case)?;
        let env = case.env()?;
        let transient = case.time.is_some();
        let time = if transient { Vars::T } else { Vars::NONE };
        let dim = crate::case::dimension(case);
        let species = match &case.species {
            Some(s) => Some(crate::species::Resolved::of(s)?),
            None => None,
        };
        let nc = mesh.n_cells;
        let mut list = Vec::new();
        let mut carried = Vec::new();
        let mut timed = false;
        for (i, s) in case.sources.iter().enumerate() {
            let key = format!("sources[{i}]");
            let name = &s.name;
            let zone = match &s.zone {
                Some(z) => match mesh.zones.iter().position(|n| n == z) {
                    Some(k) => Some(k as u32),
                    None => {
                        return Err(bad(
                            diag::SOURCE_PLACE,
                            format!("{key}.zone"),
                            format!(
                                "[[sources]] `{name}`: `{z}` is not a cell zone of the mesh; it \
                                 has {}",
                                mesh.zones
                                    .iter()
                                    .map(|z| format!("`{z}`"))
                                    .collect::<Vec<_>>()
                                    .join(", ")
                            ),
                        ));
                    }
                },
                None => None,
            };
            let profile = match &s.profile {
                Some(p) => Some(expr::value(
                    p,
                    &env,
                    Vars::SPACE,
                    &format!("{key}.profile"),
                )?),
                None => None,
            };
            let inside = |p: [f64; 3]| match &s.cells {
                Some(b) => (0..if dim == 2 { 2 } else { 3 })
                    .all(|k| p[k] >= b.lower[k] && p[k] <= b.upper[k]),
                None => true,
            };
            let mut cells = Vec::new();
            let mut weight = Vec::new();
            for c in 0..nc {
                if zone.is_some_and(|z| mesh.cell_zone[c] != z) {
                    continue;
                }
                let x = geo.cell_centroid[c];
                if !inside(x) {
                    continue;
                }
                let w = profile.as_ref().map_or(1.0, |p| p.at(x, 0.0));
                if !(w >= 0.0 && w.is_finite()) {
                    return Err(bad(
                        diag::SOURCE_PLACE,
                        format!("{key}.profile"),
                        format!(
                            "[[sources]] `{name}`: the profile is {w} at {x:?}; it must be a \
                             finite number ≥ 0"
                        ),
                    ));
                }
                if w > 0.0 {
                    cells.push(c as u32);
                    weight.push(w * geo.cell_volume[c]);
                }
            }
            let total: f64 = weight.iter().exact_sum();
            if cells.is_empty() || total <= 0.0 {
                return Err(bad(
                    diag::SOURCE_EMPTY,
                    key,
                    format!(
                        "[[sources]] `{name}` meets no cell of the mesh (zone, box and profile \
                         together)"
                    ),
                ));
            }
            let share: Vec<f64> = weight.iter().map(|w| w / total).collect();
            let volume: f64 = cells
                .iter()
                .map(|&c| geo.cell_volume[c as usize])
                .exact_sum();
            let mass = match &s.mass {
                Some(m) => Some(expr::value(m, &env, time, &format!("{key}.mass"))?),
                None => None,
            };
            let power = match &s.power {
                Some(p) => Some(expr::value(p, &env, time, &format!("{key}.power"))?),
                None => None,
            };
            timed |= mass.as_ref().is_some_and(|m| m.uses() != Vars::NONE)
                || power.as_ref().is_some_and(|p| p.uses() != Vars::NONE);
            // what the mass carries
            let mut y = Vec::new();
            let mut fields = BTreeMap::new();
            if let (Some(r), Some(c)) = (&species, &s.composition) {
                let tr: Vec<f64> = r
                    .mass_fractions(c, &format!("{key}.composition"))?
                    .iter()
                    .map(|v| v.number().unwrap_or(0.0))
                    .collect();
                let rest: f64 = 1.0 - tr.iter().sum::<f64>();
                for (n, v) in r.transported().iter().zip(&tr) {
                    fields.insert(crate::species::field_name(n), *v);
                }
                y = tr;
                y.push(rest.max(0.0));
            }
            for (k, v) in &s.scalars {
                fields.insert(k.clone(), *v);
            }
            carried.push(Carried {
                name: name.clone(),
                temperature: s.temperature,
                y,
                velocity: s.velocity.unwrap_or([0.0; 3]),
                fields,
                ambient: s.ambient.unwrap_or(0.0),
            });
            list.push(Compiled {
                name: name.clone(),
                cells,
                share,
                volume,
                mass,
                power,
                conductance: s.conductance.unwrap_or(0.0),
                force: s.force.unwrap_or([0.0; 3]),
                drag: s.drag.unwrap_or(0.0),
            });
        }
        let mut out = Self {
            list,
            carried,
            rows: Vec::new(),
            time: f64::NAN,
            timed,
        };
        out.set_time(0.0)?;
        Ok(Some(out))
    }

    /// The rows at time `t`.
    pub fn set_time(&mut self, t: f64) -> Result<()> {
        let mut rows = Vec::new();
        for (k, s) in self.list.iter().enumerate() {
            let m = s.mass.as_ref().map_or(0.0, |v| v.at([0.0; 3], t));
            let p = s.power.as_ref().map_or(0.0, |v| v.at([0.0; 3], t));
            if !(m.is_finite() && p.is_finite()) {
                return Err(bad(
                    diag::EXPR_VALUE,
                    format!("sources[{k}]"),
                    format!(
                        "[[sources]] `{}`: mass {m} kg/s, power {p} W at t = {t} s",
                        s.name
                    ),
                ));
            }
            for (&c, &w) in s.cells.iter().zip(&s.share) {
                rows.push(Row {
                    cell: c,
                    source: k as u32,
                    mass: m * w,
                    power: p * w,
                    conductance: s.conductance * w,
                    force: s.force.map(|f| f * w),
                    drag: s.drag * w,
                });
            }
        }
        self.rows = rows;
        self.time = t;
        Ok(())
    }

    /// Whether a value depends on t.
    pub fn timed(&self) -> bool {
        self.timed
    }

    /// The names of the sources.
    pub fn names(&self) -> Vec<String> {
        self.list.iter().map(|s| s.name.clone()).collect()
    }

    /// The net mass per cell (cell, kg/s), cells ascending; `None`
    /// without a mass part.
    pub fn mass_rows(&self) -> Option<Vec<(u32, f64)>> {
        let mut m: BTreeMap<u32, f64> = BTreeMap::new();
        for r in self.rows.iter().filter(|r| r.mass != 0.0) {
            *m.entry(r.cell).or_insert(0.0) += r.mass;
        }
        (!m.is_empty()).then(|| m.into_iter().collect())
    }

    /// The rows of the balances per cell: S_m and the momentum E, β.
    pub fn cell_rows(&self) -> CellRows {
        let mut m: BTreeMap<u32, (f64, [f64; 3], f64)> = BTreeMap::new();
        for r in &self.rows {
            let e = m.entry(r.cell).or_insert((0.0, [0.0; 3], 0.0));
            e.0 += r.mass;
            for i in 0..3 {
                e.1[i] += r.force[i];
            }
            e.2 += r.drag;
            if r.mass > 0.0 {
                let u = self.carried[r.source as usize].velocity;
                for (ei, ui) in e.1.iter_mut().zip(u) {
                    *ei += r.mass * ui;
                }
            } else {
                // mass that leaves takes the momentum of its cell: −S_m u
                // on the diagonal
                e.2 -= r.mass;
            }
        }
        CellRows {
            rows: m.into_iter().map(|(c, (s, e, b))| (c, s, e, b)).collect(),
        }
    }

    /// The momentum rows of the flow (as those of a spray, D250):
    /// S = E − β (u − u*) with u* = 0; `None` without a momentum part.
    pub fn momentum(&self) -> Option<crate::spray::MomentumSource> {
        let cr = self.cell_rows();
        let rows: Vec<_> = cr
            .rows
            .into_iter()
            .filter(|r| r.2 != [0.0; 3] || r.3 != 0.0)
            .collect();
        if rows.is_empty() {
            return None;
        }
        Some(crate::spray::MomentumSource {
            cells: rows.iter().map(|r| r.0).collect(),
            e: rows.iter().map(|r| r.2).collect(),
            beta: rows.iter().map(|r| r.3).collect(),
            ustar: vec![[0.0; 3]; rows.len()],
        })
    }

    /// The rows of the energy equation: the mass, the heat and the
    /// conductance per cell and source.
    pub fn heat_rows(&self) -> Option<crate::scalar::VolumeHeat> {
        let rows: Vec<Row> = self
            .rows
            .iter()
            .filter(|r| r.mass != 0.0 || r.power != 0.0 || r.conductance != 0.0)
            .copied()
            .collect();
        if rows.is_empty() {
            return None;
        }
        Some(crate::scalar::VolumeHeat {
            rows,
            carried: self.carried.clone(),
            last: Vec::new(),
            mixture: false,
        })
    }
}

/// Attaches the volume sources of `case` to the flow `fl` on `mesh`: the
/// continuity, the momentum and the energy rows (the species rows follow
/// in every outer iteration, [`prepare`]).
pub fn attach(
    fl: &mut crate::simplec::Flow,
    case: &crate::case::FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
) -> Result<()> {
    let Some(s) = Sources::new(case, mesh, geo)? else {
        return Ok(());
    };
    let t = case.time.as_ref().map_or(0.0, |t| t.start_time);
    fl.volume_sources = Some(Box::new(s));
    set_time(fl, t)
}

/// Sets the rows of the sources at time `t` (a transient case whose
/// values depend on t sets them every step).
pub fn set_time(fl: &mut crate::simplec::Flow, t: f64) -> Result<()> {
    let Some(mut s) = fl.volume_sources.take() else {
        return Ok(());
    };
    // values that do not depend on t keep their rows (set at the start)
    let fresh = s.time.is_nan() || (s.timed() && s.time != t);
    if !fresh && fl.phys.volume.is_some() {
        fl.volume_sources = Some(s);
        return Ok(());
    }
    if fresh {
        s.set_time(t)?;
    }
    let mass = s.mass_rows();
    let mom = s.momentum();
    let heat = s.heat_rows();
    fl.phys.volume = Some(Arc::new(s.cell_rows()));
    fl.volume_sources = Some(s);
    fl.volume_momentum = mom;
    if let Some(sc) = fl.scalars.as_mut() {
        sc.set_energy_volume(fl.dev.as_mut(), heat)?;
    }
    fl.set_volume_mass(mass)
}

/// Before the scalar solves of an outer iteration: the species and scalar
/// rows of the mass put in, per unit ρ V of the current density.
pub(crate) fn prepare(fl: &mut crate::simplec::Flow) -> Result<()> {
    let Some(s) = fl.volume_sources.as_deref() else {
        return Ok(());
    };
    let rows: Vec<(u32, f64, u32, f64)> = {
        let vol = &fl.disc.cell_volume;
        s.rows
            .iter()
            .filter(|r| r.mass > 0.0)
            .map(|r| {
                let c = r.cell as usize;
                (r.cell, r.mass, r.source, fl.phys.rho_at(c) * vol[c])
            })
            .collect()
    };
    let carried = s.carried.clone();
    if let Some(sc) = fl.scalars.as_mut() {
        sc.set_volume_species(
            fl.dev.as_mut(),
            (!rows.is_empty()).then_some(crate::scalar::VolumeSpecies { rows, carried }),
        )?;
    }
    Ok(())
}

/// The report of one source at the final state (`result.json`
/// `sources`, the log).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct SourceReport {
    /// The name.
    pub name: String,
    /// Its cells and their volume (m³).
    pub cells: usize,
    /// The volume of its cells (m³).
    pub volume: f64,
    /// The mass (kg/s; positive in).
    pub mass: f64,
    /// The sensible enthalpy the mass brings or takes, Σ S_m h_s (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub enthalpy: Option<f64>,
    /// The chemical enthalpy the mass brings, Σ S_m Σ_i Y_i h°_f,i (W;
    /// released when it reacts, not a term of the sensible balance).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub formation_enthalpy: Option<f64>,
    /// The heat of `power` and `conductance` (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat: Option<f64>,
    /// The force on the fluid, E − β u summed over the cells (N).
    pub force: [f64; 3],
}

/// The reports of the sources of `fl` at its final state.
pub fn reports(fl: &mut crate::simplec::Flow) -> Result<Vec<SourceReport>> {
    let Some(s) = fl.volume_sources.as_deref() else {
        return Ok(Vec::new());
    };
    let names = s.names();
    let rows = s.rows.clone();
    let carried = s.carried.clone();
    let volumes: Vec<(usize, f64)> = s.list.iter().map(|c| (c.cells.len(), c.volume)).collect();
    let u: Vec<Vec<f64>> = {
        let b = fl.f.u.all();
        let mut v = Vec::with_capacity(3);
        for x in b {
            v.push(fl.dev.download(x)?);
        }
        v
    };
    let per = match fl.scalars.as_mut() {
        Some(sc) => sc.volume_source_heat(fl.dev.as_mut())?,
        None => None,
    };
    let mut out = Vec::new();
    for (k, name) in names.iter().enumerate() {
        let mine: Vec<&Row> = rows.iter().filter(|r| r.source as usize == k).collect();
        let mut force = [0.0; 3];
        for i in 0..3 {
            force[i] = mine
                .iter()
                .map(|r| {
                    let c = r.cell as usize;
                    let (e, b) = if r.mass > 0.0 {
                        (r.force[i] + r.mass * carried[k].velocity[i], r.drag)
                    } else {
                        (r.force[i], r.drag - r.mass)
                    };
                    e - b * u[i][c]
                })
                .exact_sum();
        }
        let (enthalpy, formation, heat) = match per.as_ref().and_then(|p| p.get(k)) {
            Some(&(h, f, q)) => (Some(h), f, Some(q)),
            None => (None, None, None),
        };
        let has_mass = mine.iter().any(|r| r.mass != 0.0);
        out.push(SourceReport {
            name: name.clone(),
            cells: volumes[k].0,
            volume: volumes[k].1,
            mass: mine.iter().map(|r| r.mass).exact_sum(),
            enthalpy: enthalpy.filter(|_| has_mass),
            formation_enthalpy: formation.filter(|_| has_mass),
            heat: heat.filter(|q| *q != 0.0),
            force,
        });
    }
    Ok(out)
}

/// The log lines of the reports.
pub fn report_lines(r: &[SourceReport]) -> Vec<String> {
    r.iter()
        .map(|s| {
            let mut l = format!(
                "volume source {}: {} cells, {:.6e} m³, mass {:.6e} kg/s",
                s.name, s.cells, s.volume, s.mass
            );
            if let Some(h) = s.enthalpy {
                l.push_str(&format!(", enthalpy {h:.6e} W"));
            }
            if let Some(h) = s.formation_enthalpy {
                l.push_str(&format!(" (chemical {h:.6e} W)"));
            }
            if let Some(q) = s.heat {
                l.push_str(&format!(", heat {q:.6e} W"));
            }
            if s.force != [0.0; 3] {
                l.push_str(&format!(
                    ", force [{:.4e}, {:.4e}, {:.4e}] N",
                    s.force[0], s.force[1], s.force[2]
                ));
            }
            l
        })
        .collect()
}
