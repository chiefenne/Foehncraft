//! User-defined monitors (D425 part 3): `[[monitor]]` tables of the case,
//! one value (or three, of a force) per outer iteration or time step in
//! `monitors.csv`, a `[log] columns` entry `monitor.<name>`, and the last
//! values in `result.json` and the end-of-run summary.
//!
//! ```toml
//! [[monitor]]
//! name = "shaft_torque"
//! quantity = "torque"
//! boundaries = ["blade", "hub"]
//! axis = [0.0, 0.0, 1.0]
//!
//! [[monitor]]
//! name = "efficiency"
//! expression = "shaft_power / (mass_in * 9.81 * head)"
//! ```
//!
//! | quantity | unit | sign and columns |
//! |---|---|---|
//! | `force` | N | of the fluid on the faces: `<name>.x`, `.y`, `.z`; `parts = true` adds `.pressure_x` … `.viscous_z` |
//! | `torque` | N m | of the fluid on the faces about `axis` through `origin`, right-hand rule, the full stress (as `boundaries.csv`, D184) |
//! | `power` | W | torque × ω, ω from `omega` or the turning zone of the first boundary |
//! | `heat_flow` | W | through walls, positive into the fluid (the sign of the wall heat flux, #346) |
//! | `heat_flux` | W/m² | heat flow over the area |
//! | `mass_flow` | kg/s | positive out of the domain (as `boundary.<name>.mass_flow`) |
//! | `volume_flow` | m³/s | positive out of the domain |
//! | `area_average`, `mass_average`, `min`, `max` | of the field | over the boundary faces (mass average weighted with \|ṁ\|) |
//! | `volume_average`, `volume_integral` | of the field (× m³) | over the cells of a zone or region, or of the whole domain |
//! | `volume_deviation` | of the field | the standard deviation about the volume average, √(Σ V (φ − φ̄)² / Σ V): 0 in a mixed tank |
//! | `volume_min`, `volume_max` | of the field | over the cells |
//!
//! With `phase = "<name>"` a volume quantity of a volume-of-fluid case is
//! taken over that phase alone: every cell counts with the volume of the
//! phase in it, and the extremes are those of the cells that the phase
//! fills at least by half. A `volume_integral` of a phase without a
//! `field` is the volume of the phase.
//! | `coefficient` | - | of the force monitor `of` along `direction` over q A, or of the torque monitor `of` over q A `length` |
//!
//! Every sum is exact (`exact_sum`), so `monitors.csv` has the same bytes
//! on any thread count (D84). The values come from the gathered state, so
//! a run on ranks writes them from rank 0 (the other ranks write into their
//! scratch folder), and a GPU run from the state it downloads.

use crate::bc::BoundaryCondition;
use crate::case::{FlowCase, wall_face_transposed, wall_face_values};
use crate::diag::{self, Diagnostic};
use crate::simplec::Solution;
use anyhow::Result;
use foehncraft_core::exact::exact_sum;
use foehncraft_mesh::Geometry;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::geometry::{cross, dot, norm, sub};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// A `[[monitor]]` table.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MonitorSection {
    /// Name: the column of `monitors.csv` (lower-case letters, digits and
    /// `_`, starting with a letter), unique.
    pub name: String,
    /// `force`, `torque`, `power`, `heat_flow`, `heat_flux`, `mass_flow`,
    /// `volume_flow`, `area_average`, `mass_average`, `min`, `max`,
    /// `volume_average`, `volume_integral`, `volume_deviation` (standard
    /// deviation), `volume_min`, `volume_max` or `coefficient`; leave out
    /// with `expression`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub quantity: Option<String>,
    /// The boundaries of a face quantity.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<String>,
    /// The cell zone of a volume quantity (without `zone` and `region`: all
    /// cells).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub zone: Option<String>,
    /// The region (`[regions.<name>]`) of a volume quantity.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub region: Option<String>,
    /// A phase of `[[vof.phase]]`: the volume quantity is taken over this
    /// phase alone (every cell counts with the volume of the phase in it;
    /// `volume_min` and `volume_max`: the cells it fills at least by half).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phase: Option<String>,
    /// The field of an average, extreme or integral: `pressure`,
    /// `velocity_x`, `velocity_y`, `velocity_z`, `speed`, `temperature` or
    /// the name of a scalar (a `volume_integral` of a `phase` without a
    /// field: the volume of the phase).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub field: Option<String>,
    /// Torque, power: the axis (any length, the positive sense by the
    /// right-hand rule).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Torque, power: a point on the axis (default the origin, m).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub origin: Option<[f64; 3]>,
    /// Power: the speed about `axis` (rad/s); default the rotation of the
    /// turning zone (MRF, sliding mesh) of the first boundary.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub omega: Option<f64>,
    /// Force: also the pressure and viscous parts.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub parts: bool,
    /// Coefficient: the force or torque monitor it is made of.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub of: Option<String>,
    /// Coefficient of a force: the direction (any length).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub direction: Option<[f64; 3]>,
    /// Coefficient: reference area (m²); default `[output.coefficients]
    /// area`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub area: Option<f64>,
    /// Coefficient of a torque: reference length (m); default
    /// `[output.reference] length`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// A formula of other monitors (scalar monitors by name, force
    /// components as `<name>_x`, `_y`, `_z`) and of `[constants]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expression: Option<String>,
    /// The unit of an expression (default `-`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
}

/// `[monitors]`: the cadence of all monitors.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MonitorsSection {
    /// A row of `monitors.csv` every N outer iterations (steady) or time
    /// steps (transient); 0 (default): every outer iteration of a steady
    /// run, every `[output] monitor_every` steps (or at
    /// `monitor_interval`) of a transient one.
    pub every: usize,
}

impl MonitorsSection {
    /// No key set.
    pub fn is_empty(&self) -> bool {
        self.every == 0
    }
}

/// The quantities.
pub const QUANTITIES: &[&str] = &[
    "force",
    "torque",
    "power",
    "heat_flow",
    "heat_flux",
    "mass_flow",
    "volume_flow",
    "area_average",
    "mass_average",
    "min",
    "max",
    "volume_average",
    "volume_integral",
    "volume_deviation",
    "volume_min",
    "volume_max",
    "coefficient",
];

const FACE_FIELDS: &[&str] = &[
    "pressure",
    "velocity_x",
    "velocity_y",
    "velocity_z",
    "speed",
];

fn err(code: &'static str, key: &str, message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, message).key(key))
}

fn quantity_of(m: &MonitorSection) -> &str {
    if m.expression.is_some() {
        "expression"
    } else {
        m.quantity.as_deref().unwrap_or("")
    }
}

fn is_face(q: &str) -> bool {
    matches!(
        q,
        "force"
            | "torque"
            | "power"
            | "heat_flow"
            | "heat_flux"
            | "mass_flow"
            | "volume_flow"
            | "area_average"
            | "mass_average"
            | "min"
            | "max"
    )
}

fn is_volume(q: &str) -> bool {
    matches!(
        q,
        "volume_average" | "volume_integral" | "volume_deviation" | "volume_min" | "volume_max"
    )
}

/// The volume of a phase: a `volume_integral` of a `phase` without a field.
fn is_phase_volume(m: &MonitorSection) -> bool {
    quantity_of(m) == "volume_integral" && m.phase.is_some() && m.field.is_none()
}

/// The unit of a field (`None`: not a field of the case).
fn field_unit(case: &FlowCase, f: &str) -> Option<&'static str> {
    match f {
        "pressure" => Some("Pa"),
        "velocity_x" | "velocity_y" | "velocity_z" | "speed" => Some("m/s"),
        "temperature" if case.energy.is_some() => Some("K"),
        s if case.scalars.contains_key(s) => Some("-"),
        _ => None,
    }
}

/// The names an expression refers to.
fn names_of(e: &str) -> Vec<String> {
    crate::expr::names(e)
}

/// The variables a monitor gives to expressions.
fn variables(m: &MonitorSection) -> Vec<String> {
    if quantity_of(m) == "force" {
        ["x", "y", "z"]
            .iter()
            .map(|c| format!("{}_{c}", m.name))
            .collect()
    } else {
        vec![m.name.clone()]
    }
}

/// The order in which the monitors are evaluated: expressions after the
/// monitors they use (a cycle or an unknown name is an error).
fn order(case: &FlowCase) -> Result<Vec<usize>> {
    let ms = &case.monitors;
    let mut done: Vec<bool> = vec![false; ms.len()];
    let mut out = Vec::new();
    let provides = |i: usize| variables(&ms[i]);
    let deps: Vec<Vec<usize>> = ms
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let mut d = Vec::new();
            if let Some(e) = &m.expression {
                for n in names_of(e) {
                    if let Some(j) = (0..ms.len()).find(|&j| provides(j).contains(&n)) {
                        d.push(j);
                    }
                }
            }
            if quantity_of(m) == "coefficient"
                && let Some(o) = &m.of
                && let Some(j) = ms.iter().position(|x| &x.name == o)
            {
                d.push(j);
            }
            if d.contains(&i) {
                d.push(usize::MAX);
            }
            d
        })
        .collect();
    while out.len() < ms.len() {
        let before = out.len();
        for i in 0..ms.len() {
            if !done[i] && deps[i].iter().all(|&j| j != usize::MAX && done[j]) {
                done[i] = true;
                out.push(i);
            }
        }
        if out.len() == before {
            let names: Vec<&str> = (0..ms.len())
                .filter(|&i| !done[i])
                .map(|i| ms[i].name.as_str())
                .collect();
            return Err(err(
                diag::MONITOR_EXPRESSION,
                "monitor",
                format!(
                    "[[monitor]] expressions refer to each other in a cycle: {}",
                    names.join(", ")
                ),
            ));
        }
    }
    Ok(out)
}

/// Checks the `[[monitor]]` tables against the case (the boundaries, zones
/// and regions against the mesh are checked by [`Monitors::build`]).
pub fn validate(case: &FlowCase) -> Result<()> {
    let mut names = std::collections::BTreeSet::new();
    for (i, m) in case.monitors.iter().enumerate() {
        let key = format!("monitor[{i}]");
        let ok = m
            .name
            .chars()
            .next()
            .is_some_and(|c| c.is_ascii_lowercase())
            && m.name
                .chars()
                .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_');
        if !ok || crate::expr::reserved(&m.name) {
            return Err(err(
                diag::MONITOR_NAME,
                &key,
                format!(
                    "[[monitor]] name `{}`: use lower-case letters, digits and `_`, starting with \
                     a letter, and no name of the expressions",
                    m.name
                ),
            ));
        }
        if !names.insert(m.name.clone()) {
            return Err(err(
                diag::MONITOR_NAME,
                &key,
                format!("[[monitor]] {}: the name is used twice", m.name),
            ));
        }
        let q = quantity_of(m);
        if m.expression.is_some() && m.quantity.is_some() {
            return Err(err(
                diag::MONITOR_QUANTITY,
                &key,
                format!(
                    "[[monitor]] {}: give `quantity` or `expression`, not both",
                    m.name
                ),
            ));
        }
        if q != "expression" && !QUANTITIES.contains(&q) {
            return Err(err(
                diag::MONITOR_QUANTITY,
                &key,
                format!(
                    "[[monitor]] {}: unknown quantity `{q}`; known: {}, or an `expression`",
                    m.name,
                    QUANTITIES.join(", ")
                ),
            ));
        }
        let missing = |what: &str| {
            err(
                diag::MONITOR_KEY,
                &key,
                format!("[[monitor]] {}: quantity `{q}` needs {what}", m.name),
            )
        };
        if is_face(q) {
            if m.boundaries.is_empty() {
                return Err(missing("`boundaries`"));
            }
            for b in &m.boundaries {
                if !case.boundary.contains_key(b) {
                    return Err(err(
                        diag::MONITOR_PLACE,
                        &key,
                        format!("[[monitor]] {}: unknown boundary `{b}`", m.name),
                    ));
                }
            }
        }
        if is_volume(q) && m.zone.is_some() && m.region.is_some() {
            return Err(missing("one of `zone` and `region`, not both"));
        }
        if let Some(p) = &m.phase {
            if !is_volume(q) {
                return Err(err(
                    diag::MONITOR_KEY,
                    &key,
                    format!(
                        "[[monitor]] {}: `phase` belongs to a volume quantity, not to `{q}`",
                        m.name
                    ),
                ));
            }
            if !case.vof.phase.iter().any(|x| &x.name == p) {
                let known: Vec<&str> = case.vof.phase.iter().map(|x| x.name.as_str()).collect();
                return Err(err(
                    diag::MONITOR_PLACE,
                    &key,
                    format!(
                        "[[monitor]] {}: unknown phase `{p}`; the phases of [vof]: {}",
                        m.name,
                        if known.is_empty() {
                            "none".into()
                        } else {
                            known.join(", ")
                        }
                    ),
                ));
            }
        }
        if let Some(r) = &m.region
            && !case.regions.contains_key(r)
        {
            return Err(err(
                diag::MONITOR_PLACE,
                &key,
                format!("[[monitor]] {}: unknown region `{r}`", m.name),
            ));
        }
        if matches!(q, "torque" | "power") {
            match m.axis {
                None => return Err(missing("`axis`")),
                Some(a) if norm(a) == 0.0 => return Err(missing("an `axis` of non-zero length")),
                _ => {}
            }
        }
        if (matches!(q, "area_average" | "mass_average" | "min" | "max") || is_volume(q))
            && !is_phase_volume(m)
        {
            let f = m.field.as_deref().ok_or_else(|| missing("`field`"))?;
            if field_unit(case, f).is_none() {
                return Err(err(
                    diag::MONITOR_FIELD,
                    &key,
                    format!(
                        "[[monitor]] {}: unknown field `{f}`; known: pressure, velocity_x, \
                         velocity_y, velocity_z, speed{}{}",
                        m.name,
                        if case.energy.is_some() {
                            ", temperature"
                        } else {
                            ""
                        },
                        case.scalars
                            .keys()
                            .map(|s| format!(", {s}"))
                            .collect::<String>()
                    ),
                ));
            }
            if is_face(q)
                && !FACE_FIELDS.contains(&f)
                && f != "temperature"
                && !case.scalars.contains_key(f)
            {
                return Err(missing("a field of the boundary faces"));
            }
        }
        if matches!(q, "heat_flow" | "heat_flux") {
            if case.energy.is_none() {
                return Err(err(
                    diag::MONITOR_PHYSICS,
                    &key,
                    format!(
                        "[[monitor]] {}: `{q}` needs the energy equation ([energy])",
                        m.name
                    ),
                ));
            }
            for b in &m.boundaries {
                if !matches!(case.boundary.get(b), Some(BoundaryCondition::Wall { .. })) {
                    return Err(err(
                        diag::MONITOR_PHYSICS,
                        &key,
                        format!(
                            "[[monitor]] {}: `{q}` is taken over walls; `{b}` is not a wall \
                             (the heat an inlet or outlet carries is in the heat balance)",
                            m.name
                        ),
                    ));
                }
            }
        }
        if q == "power" && m.omega.is_none() && case.turning().is_empty() {
            return Err(err(
                diag::MONITOR_PHYSICS,
                &key,
                format!(
                    "[[monitor]] {}: `power` needs `omega`, or a turning zone ([[mrf]], \
                     [[sliding]]) whose speed it takes",
                    m.name
                ),
            ));
        }
        if q == "coefficient" {
            let o = m.of.as_deref().ok_or_else(|| missing("`of`"))?;
            let target = case.monitors.iter().find(|x| x.name == o);
            match target.map(quantity_of) {
                Some("force") => {
                    if m.direction.is_none_or(|d| norm(d) == 0.0) {
                        return Err(missing("a `direction` (of a force)"));
                    }
                }
                Some("torque") => {
                    if m.length.or(case.output.reference.length).is_none() {
                        return Err(missing(
                            "a `length` or [output.reference] length (of a torque)",
                        ));
                    }
                }
                _ => {
                    return Err(err(
                        diag::MONITOR_KEY,
                        &key,
                        format!(
                            "[[monitor]] {}: `of = \"{o}\"` must name a force or torque monitor",
                            m.name
                        ),
                    ));
                }
            }
            if reference_q(case).is_none() {
                return Err(err(
                    diag::MONITOR_PHYSICS,
                    &key,
                    format!(
                        "[[monitor]] {}: a coefficient needs the reference velocity \
                         ([output.reference] velocity or [output.coefficients] velocity)",
                        m.name
                    ),
                ));
            }
            if m.area
                .or(case.output.coefficients.as_ref().map(|c| c.area))
                .is_none()
            {
                return Err(missing("an `area` or [output.coefficients] area"));
            }
        }
        if let Some(e) = &m.expression {
            let env = case.env()?;
            for n in names_of(e) {
                let known = case.monitors.iter().any(|x| variables(x).contains(&n))
                    || env.constants.contains_key(&n)
                    || env.tables.contains_key(&n)
                    || crate::expr::reserved(&n);
                if !known {
                    return Err(err(
                        diag::MONITOR_EXPRESSION,
                        &key,
                        format!(
                            "[[monitor]] {}: the expression uses `{n}`, which is no monitor (a \
                             force gives `<name>_x`, `_y`, `_z`) and no constant",
                            m.name
                        ),
                    ));
                }
            }
        }
    }
    order(case)?;
    Ok(())
}

/// ½ ρ_ref U_ref² of the case.
fn reference_q(case: &FlowCase) -> Option<f64> {
    let r = &case.output.reference;
    let u = r
        .velocity
        .or(case.output.coefficients.as_ref().map(|c| c.velocity))?;
    let rho = r.density.unwrap_or(case.rho());
    Some(0.5 * rho * u * u)
}

/// One monitor resolved on the mesh.
#[derive(Debug, Clone)]
pub(crate) struct Resolved {
    pub(crate) name: String,
    pub(crate) quantity: String,
    /// The boundary faces (indices into the faces of the mesh).
    pub(crate) faces: Vec<usize>,
    /// The cells of a volume quantity.
    pub(crate) cells: Vec<usize>,
    /// The place of its phase in `[[vof.phase]]`.
    pub(crate) phase: Option<usize>,
    pub(crate) field: Option<String>,
    pub(crate) axis: [f64; 3],
    pub(crate) origin: [f64; 3],
    pub(crate) omega: f64,
    pub(crate) parts: bool,
    pub(crate) of: Option<usize>,
    pub(crate) direction: [f64; 3],
    pub(crate) scale: f64,
    pub(crate) expression: Option<String>,
    pub(crate) unit: String,
    /// Faces of walls (by position in `faces`).
    pub(crate) wall: Vec<bool>,
    /// The first column of this monitor in the row.
    pub(crate) column: usize,
}

/// The last value of one column of `monitors.csv` (`result.json`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct MonitorValue {
    /// The column name (`<name>`, or `<name>.x` of a force).
    pub name: String,
    /// Its unit.
    pub unit: String,
    /// The value.
    pub value: f64,
}

/// The monitors of a run on its mesh.
#[derive(Debug, Clone)]
pub struct Monitors {
    pub(crate) list: Vec<Resolved>,
    order: Vec<usize>,
    columns: Vec<crate::csvhead::Column>,
}

fn unit_vec(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    [a[0] / n, a[1] / n, a[2] / n]
}

impl Monitors {
    /// The monitors of `case` on `mesh`; `None` without `[[monitor]]`.
    pub fn build(case: &FlowCase, mesh: &Mesh) -> Result<Option<Self>> {
        if case.monitors.is_empty() {
            return Ok(None);
        }
        // (the flow runs on its own part of the mesh, without the solids)
        if let Some(view) = &case.fluid_view
            && let Some((i, m, r)) = case.monitors.iter().enumerate().find_map(|(i, m)| {
                let r = m.region.as_ref()?;
                let solid = view.full_case.regions.contains_key(r) && !case.regions.contains_key(r);
                solid.then_some((i, m, r))
            })
        {
            return Err(err(
                diag::MONITOR_PLACE,
                &format!("monitor[{i}]"),
                format!(
                    "[[monitor]] {}: the region `{r}` is a solid, and a monitor sees the cells of \
                     the flow only; watch the heat flow through its walls or the temperature at \
                     the outlet",
                    m.name
                ),
            ));
        }
        validate(case)?;
        let rotors = crate::rotor::rotors(case, mesh);
        let mut list = Vec::new();
        let mut columns = Vec::new();
        for (i, m) in case.monitors.iter().enumerate() {
            let key = format!("monitor[{i}]");
            let q = quantity_of(m).to_string();
            let mut faces = Vec::new();
            let mut wall = Vec::new();
            let mut first_boundary = None;
            for b in &m.boundaries {
                let Some((bi, p)) = mesh
                    .boundaries
                    .iter()
                    .enumerate()
                    .find(|(_, p)| &p.name == b)
                else {
                    return Err(err(
                        diag::MONITOR_PLACE,
                        &key,
                        format!("[[monitor]] {}: the mesh has no boundary `{b}`", m.name),
                    ));
                };
                first_boundary.get_or_insert(bi);
                let w = matches!(case.boundary.get(b), Some(BoundaryCondition::Wall { .. }));
                for f in p.range() {
                    faces.push(f);
                    wall.push(w);
                }
            }
            let mut cells = Vec::new();
            if is_volume(&q) && m.zone.is_none() && m.region.is_none() {
                cells = (0..mesh.n_cells).collect();
            } else if is_volume(&q) {
                let zones: Vec<String> = match (&m.zone, &m.region) {
                    (Some(z), _) => vec![z.clone()],
                    (None, Some(r)) => case.regions[r].zones.clone(),
                    _ => Vec::new(),
                };
                let ids: Vec<u32> = zones
                    .iter()
                    .filter_map(|z| mesh.zones.iter().position(|n| n == z))
                    .map(|k| k as u32)
                    .collect();
                cells = (0..mesh.n_cells)
                    .filter(|&c| ids.contains(&mesh.cell_zone[c]))
                    .collect();
                if cells.is_empty() {
                    return Err(err(
                        diag::MONITOR_PLACE,
                        &key,
                        format!(
                            "[[monitor]] {}: no cell of the flow mesh is in {} (a zone of a \
                             solid region is not available yet)",
                            m.name,
                            zones.join(", ")
                        ),
                    ));
                }
            }
            let axis = m.axis.map_or([0.0, 0.0, 1.0], unit_vec);
            let omega = match (q.as_str(), m.omega) {
                ("power", Some(w)) => w,
                ("power", None) => {
                    let r = first_boundary
                        .and_then(|b| rotors.iter().find(|r| r.walls.contains(&b)))
                        .or(rotors.first());
                    match r {
                        Some(r) => dot(r.turning.omega, axis),
                        None => {
                            return Err(err(
                                diag::MONITOR_PHYSICS,
                                &key,
                                format!(
                                    "[[monitor]] {}: no turning zone gives the speed of `power`",
                                    m.name
                                ),
                            ));
                        }
                    }
                }
                _ => 0.0,
            };
            let of =
                m.of.as_ref()
                    .and_then(|o| case.monitors.iter().position(|x| &x.name == o));
            let scale = if q == "coefficient" {
                let area = m
                    .area
                    .or(case.output.coefficients.as_ref().map(|c| c.area))
                    .unwrap_or(1.0);
                let len = match of.map(|j| quantity_of(&case.monitors[j])) {
                    Some("torque") => m.length.or(case.output.reference.length).unwrap_or(1.0),
                    _ => 1.0,
                };
                1.0 / (reference_q(case).unwrap_or(1.0) * area * len)
            } else {
                1.0
            };
            let unit = match q.as_str() {
                "force" => "N".to_string(),
                "torque" => "N m".into(),
                "power" | "heat_flow" => "W".into(),
                "heat_flux" => "W/m²".into(),
                "mass_flow" => "kg/s".into(),
                "volume_flow" => "m³/s".into(),
                "coefficient" => "-".into(),
                "expression" => m.unit.clone().unwrap_or_else(|| "-".into()),
                "volume_integral" if is_phase_volume(m) => "m³".into(),
                "volume_integral" => {
                    format!(
                        "{} m³",
                        field_unit(case, m.field.as_deref().unwrap_or("")).unwrap_or("-")
                    )
                }
                _ => field_unit(case, m.field.as_deref().unwrap_or(""))
                    .unwrap_or("-")
                    .into(),
            };
            let label = label(m, &q);
            let column = columns.len();
            let col = |name: String, label: String, unit: &str| crate::csvhead::Column {
                name,
                unit: Some(unit.into()),
                label,
                group: "monitor".into(),
                role: None,
                log: false,
            };
            if q == "force" {
                for c in ["x", "y", "z"] {
                    columns.push(col(format!("{}.{c}", m.name), format!("{label}, {c}"), "N"));
                }
                if m.parts {
                    for part in ["pressure", "viscous"] {
                        for c in ["x", "y", "z"] {
                            columns.push(col(
                                format!("{}.{part}_{c}", m.name),
                                format!("{label}, {part} part, {c}"),
                                "N",
                            ));
                        }
                    }
                }
            } else {
                columns.push(col(m.name.clone(), label, &unit));
            }
            list.push(Resolved {
                name: m.name.clone(),
                quantity: q,
                faces,
                cells,
                phase: m
                    .phase
                    .as_ref()
                    .and_then(|p| case.vof.phase.iter().position(|x| &x.name == p)),
                field: m.field.clone(),
                axis,
                origin: m.origin.unwrap_or([0.0; 3]),
                omega,
                parts: m.parts,
                of,
                direction: m.direction.map_or([1.0, 0.0, 0.0], unit_vec),
                scale,
                expression: m.expression.clone(),
                unit,
                wall,
                column,
            });
        }
        Ok(Some(Self {
            list,
            order: order(case)?,
            columns,
        }))
    }

    /// The monitors in the order their values follow from each other
    /// (places in the list).
    pub(crate) fn order(&self) -> &[usize] {
        &self.order
    }

    /// The columns of the values (after the index columns).
    pub fn columns(&self) -> &[crate::csvhead::Column] {
        &self.columns
    }

    /// The columns with the values of `row` (`result.json`); empty
    /// when no row was evaluated.
    pub fn values(&self, row: &[f64]) -> Vec<MonitorValue> {
        if row.len() != self.columns.len() {
            return Vec::new();
        }
        self.columns
            .iter()
            .zip(row)
            .map(|(c, v)| MonitorValue {
                name: c.name.clone(),
                unit: c.unit.clone().unwrap_or_default(),
                value: *v,
            })
            .collect()
    }

    /// The lines of the end-of-run summary: one per column.
    pub fn summary_lines(&self, row: &[f64]) -> Vec<String> {
        self.values(row)
            .into_iter()
            .map(|v| {
                let u = if v.unit.is_empty() || v.unit == "-" {
                    String::new()
                } else {
                    format!(" {}", v.unit)
                };
                format!("monitor {} = {:.6e}{u}", v.name, v.value)
            })
            .collect()
    }

    /// The header row of `monitors.csv`: `iteration` (steady) or
    /// `step,time` (transient), then the monitor columns.
    pub fn csv_head(&self, transient: bool) -> String {
        let mut h = String::from(if transient { "step,time" } else { "iteration" });
        for c in &self.columns {
            h.push(',');
            h.push_str(&c.name);
        }
        h
    }

    /// The comment block of `monitors.csv` (CSV header version 2), with
    /// the unit, label and group of every monitor column.
    pub fn preamble(&self, case: &str, transient: bool) -> String {
        let head = self.csv_head(transient);
        let solve = if transient {
            crate::csvhead::Solve::Transient
        } else {
            crate::csvhead::Solve::Steady
        };
        let mut h = crate::csvhead::Header::new("monitors", case, &head).solve(solve);
        for c in &self.columns {
            h = h.column(c.clone());
        }
        h.block()
    }

    /// A row of `monitors.csv`: `index` (`it` or `step,time`) and the
    /// values.
    pub fn csv_row(index: &str, row: &[f64]) -> String {
        let mut r = String::from(index);
        for v in row {
            let _ = std::fmt::Write::write_fmt(&mut r, format_args!(",{v:e}"));
        }
        r
    }

    /// The names and units of the monitors (one per monitor; a force by
    /// its magnitude is not given: its components are columns).
    pub fn names(&self) -> Vec<(String, String)> {
        self.list
            .iter()
            .map(|m| (m.name.clone(), m.unit.clone()))
            .collect()
    }

    /// The value of monitor `name` in a row of [`Monitors::evaluate`]: its
    /// value, or the magnitude of a force.
    pub fn value_of(&self, row: &[f64], name: &str) -> Option<f64> {
        let m = self.list.iter().find(|m| m.name == name)?;
        if m.quantity == "force" {
            let v = &row[m.column..m.column + 3];
            Some(norm([v[0], v[1], v[2]]))
        } else {
            row.get(m.column).copied()
        }
    }

    /// The values of all monitors in the state `sol` on `mesh`, in the
    /// order of [`Monitors::columns`].
    pub fn evaluate(
        &self,
        case: &FlowCase,
        sol: &Solution,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<Vec<f64>> {
        let ni = mesh.n_interior_faces();
        let mut row = vec![0.0; self.columns.len()];
        let heat = if self
            .list
            .iter()
            .any(|m| matches!(m.quantity.as_str(), "heat_flow" | "heat_flux"))
        {
            Some(crate::derived::wall_heat(case, mesh, geo, sol)?)
        } else {
            None
        };
        let offsets = case
            .pressure_frame
            .as_ref()
            .and_then(|f| f.cell_offsets(case, mesh));
        let env = if self.list.iter().any(|m| m.expression.is_some()) {
            Some(case.env()?)
        } else {
            None
        };
        // the values each monitor gives to expressions
        let mut vars: Vec<(String, f64)> = Vec::new();
        for &i in &self.order {
            let m = &self.list[i];
            let face_force = |f: usize, w: bool| -> ([f64; 3], [f64; 3], [f64; 3]) {
                let s = geo.face_area[f];
                if w {
                    let (pf, fv, _) = wall_face_values(sol, geo, f, ni);
                    let tr = wall_face_transposed(sol, geo, f, ni);
                    ([pf * s[0], pf * s[1], pf * s[2]], fv, tr)
                } else {
                    let pf = sol.pb[f - ni];
                    ([pf * s[0], pf * s[1], pf * s[2]], [0.0; 3], [0.0; 3])
                }
            };
            let sum = |v: Vec<f64>| exact_sum(&v);
            match m.quantity.as_str() {
                "force" => {
                    let fs: Vec<_> = m
                        .faces
                        .iter()
                        .zip(&m.wall)
                        .map(|(&f, &w)| face_force(f, w))
                        .collect();
                    for k in 0..3 {
                        let p = sum(fs.iter().map(|x| x.0[k]).collect());
                        let v = sum(fs.iter().map(|x| x.1[k]).collect());
                        row[m.column + k] = sum(fs.iter().map(|x| x.0[k] + x.1[k]).collect());
                        if m.parts {
                            row[m.column + 3 + k] = p;
                            row[m.column + 6 + k] = v;
                        }
                    }
                }
                "torque" | "power" => {
                    let t = sum(m
                        .faces
                        .iter()
                        .zip(&m.wall)
                        .map(|(&f, &w)| {
                            let (p, v, tr) = face_force(f, w);
                            let ff = [
                                p[0] + v[0] + tr[0],
                                p[1] + v[1] + tr[1],
                                p[2] + v[2] + tr[2],
                            ];
                            dot(m.axis, cross(sub(geo.face_centroid[f], m.origin), ff))
                        })
                        .collect());
                    row[m.column] = if m.quantity == "power" {
                        t * m.omega
                    } else {
                        t
                    };
                }
                "heat_flow" | "heat_flux" => {
                    let h = heat.as_ref().expect("computed above");
                    let q = sum(m
                        .faces
                        .iter()
                        .map(|&f| h.flux[f - ni] * norm(geo.face_area[f]))
                        .collect());
                    row[m.column] = if m.quantity == "heat_flux" {
                        let a = sum(m.faces.iter().map(|&f| norm(geo.face_area[f])).collect());
                        if a > 0.0 { q / a } else { 0.0 }
                    } else {
                        q
                    };
                }
                "mass_flow" => {
                    row[m.column] = sum(m
                        .faces
                        .iter()
                        .map(|&f| sol.mass_flux[f] - sol.phys.grid_flux_at(f))
                        .collect());
                }
                "volume_flow" => {
                    row[m.column] = sum(m
                        .faces
                        .iter()
                        .map(|&f| dot(sol.ub.get(f - ni), geo.face_area[f]))
                        .collect());
                }
                "area_average" | "mass_average" | "min" | "max" => {
                    let field = m.field.as_deref().unwrap_or("");
                    let vals = face_values(sol, mesh, field, &m.faces, ni, offsets.as_deref())?;
                    row[m.column] = match m.quantity.as_str() {
                        "min" => vals.iter().copied().fold(f64::INFINITY, f64::min),
                        "max" => vals.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                        q => {
                            let w: Vec<f64> = m
                                .faces
                                .iter()
                                .map(|&f| {
                                    if q == "mass_average" {
                                        (sol.mass_flux[f] - sol.phys.grid_flux_at(f)).abs()
                                    } else {
                                        norm(geo.face_area[f])
                                    }
                                })
                                .collect();
                            let ws = exact_sum(&w);
                            let s = sum(vals.iter().zip(&w).map(|(v, w)| v * w).collect());
                            if ws > 0.0 { s / ws } else { 0.0 }
                        }
                    };
                }
                q if is_volume(q) => {
                    let vals = match m.field.as_deref() {
                        Some(f) => cell_values(sol, f, &m.cells, offsets.as_deref())?,
                        None => vec![1.0; m.cells.len()],
                    };
                    let share = phase_share(sol, m)?;
                    let of = |i: usize| share.as_ref().map_or(1.0, |s| s[i]);
                    if matches!(q, "volume_min" | "volume_max") {
                        let inside = (0..vals.len()).filter(|&i| of(i) >= 0.5).map(|i| vals[i]);
                        let v = if q == "volume_min" {
                            inside.fold(f64::INFINITY, f64::min)
                        } else {
                            inside.fold(f64::NEG_INFINITY, f64::max)
                        };
                        // no cell holds the phase: there is no extreme
                        row[m.column] = if v.is_finite() { v } else { 0.0 };
                    } else {
                        let w: Vec<f64> = m
                            .cells
                            .iter()
                            .enumerate()
                            .map(|(i, &c)| geo.cell_volume[c] * of(i))
                            .collect();
                        let s = sum(vals.iter().zip(&w).map(|(v, w)| v * w).collect());
                        let ws = exact_sum(&w);
                        let mean = if ws > 0.0 { s / ws } else { 0.0 };
                        row[m.column] = match q {
                            "volume_integral" => s,
                            "volume_deviation" if ws > 0.0 => {
                                let d = sum(vals
                                    .iter()
                                    .zip(&w)
                                    .map(|(v, w)| w * (v - mean) * (v - mean))
                                    .collect());
                                (d / ws).max(0.0).sqrt()
                            }
                            _ => mean,
                        };
                    }
                }
                "coefficient" => {
                    let o = &self.list[m.of.expect("validated")];
                    let v = if o.quantity == "force" {
                        let f = &row[o.column..o.column + 3];
                        dot([f[0], f[1], f[2]], m.direction)
                    } else {
                        row[o.column]
                    };
                    row[m.column] = v * m.scale;
                }
                "expression" => {
                    let mut env = env.clone().expect("made above");
                    for (n, v) in &vars {
                        env.constants.insert(n.clone(), *v);
                    }
                    let p = crate::expr::compile(
                        m.expression.as_deref().unwrap_or("0"),
                        &env,
                        crate::expr::Vars::NONE,
                        &format!("monitor.{}", m.name),
                    )?;
                    row[m.column] = p.eval_at([0.0; 3], 0.0);
                }
                _ => {}
            }
            if m.quantity == "force" {
                for (k, c) in ["x", "y", "z"].iter().enumerate() {
                    vars.push((format!("{}_{c}", m.name), row[m.column + k]));
                }
            } else {
                vars.push((m.name.clone(), row[m.column]));
            }
        }
        Ok(row)
    }
}

/// Plain words of a monitor.
fn label(m: &MonitorSection, q: &str) -> String {
    let on = m.boundaries.join(", ");
    let place = m
        .zone
        .as_ref()
        .map(|z| format!("zone {z}"))
        .or(m.region.as_ref().map(|r| format!("region {r}")))
        .unwrap_or_else(|| "the domain".into());
    let place = match &m.phase {
        Some(p) => format!("{p} in {place}"),
        None => place,
    };
    let f = m.field.as_deref().unwrap_or("");
    match q {
        "force" => format!("Force of the fluid on {on}"),
        "torque" => format!("Torque of the fluid on {on} about the axis"),
        "power" => format!("Power on {on}, torque times omega"),
        "heat_flow" => format!("Heat flow into the fluid through {on}"),
        "heat_flux" => format!("Mean heat flux into the fluid through {on}"),
        "mass_flow" => format!("Mass flow out through {on}"),
        "volume_flow" => format!("Volume flow out through {on}"),
        "area_average" => format!("Area average of {f} on {on}"),
        "mass_average" => format!("Mass-flow average of {f} on {on}"),
        "min" => format!("Smallest {f} on {on}"),
        "max" => format!("Largest {f} on {on}"),
        "volume_average" => format!("Volume average of {f} in {place}"),
        "volume_integral" if is_phase_volume(m) => format!("Volume of {place}"),
        "volume_deviation" => format!("Standard deviation of {f} in {place}"),
        "volume_min" => format!("Smallest {f} in {place}"),
        "volume_max" => format!("Largest {f} in {place}"),
        "volume_integral" => format!("Volume integral of {f} in {place}"),
        "coefficient" => format!("Coefficient of {}", m.of.as_deref().unwrap_or("")),
        _ => format!("= {}", m.expression.as_deref().unwrap_or("")),
    }
}

fn scalar<'a>(sol: &'a Solution, field: &str) -> Result<&'a crate::scalar::ScalarState> {
    sol.state
        .scalars
        .iter()
        .find(|s| s.name == field)
        .ok_or_else(|| {
            err(
                diag::MONITOR_FIELD,
                "monitor",
                format!("[[monitor]]: the run has no field `{field}`"),
            )
        })
}

/// The values of `field` on the boundary faces `faces`.
fn face_values(
    sol: &Solution,
    mesh: &Mesh,
    field: &str,
    faces: &[usize],
    ni: usize,
    offsets: Option<&[f64]>,
) -> Result<Vec<f64>> {
    let off = |f: usize| offsets.map_or(0.0, |o| o[mesh.owner[f] as usize]);
    Ok(match field {
        "pressure" => faces.iter().map(|&f| sol.pb[f - ni] + off(f)).collect(),
        "velocity_x" | "velocity_y" | "velocity_z" | "speed" => faces
            .iter()
            .map(|&f| {
                let u = sol.ub.get(f - ni);
                match field {
                    "velocity_x" => u[0],
                    "velocity_y" => u[1],
                    "velocity_z" => u[2],
                    _ => norm(u),
                }
            })
            .collect(),
        s => {
            let st = scalar(sol, s)?;
            let w = st.wall.as_ref().ok_or_else(|| {
                err(
                    diag::MONITOR_FIELD,
                    "monitor",
                    format!("[[monitor]]: no boundary values of `{s}` in this state"),
                )
            })?;
            faces
                .iter()
                .map(|&f| {
                    let fb = f - ni;
                    w.a[fb] * st.phi[mesh.owner[f] as usize] + w.b[fb]
                })
                .collect()
        }
    })
}

/// The share of the monitor's phase in each of its cells (0 to 1); `None`
/// for a monitor without a phase.
fn phase_share(sol: &Solution, m: &Resolved) -> Result<Option<Vec<f64>>> {
    let Some(p) = m.phase else {
        return Ok(None);
    };
    let a = sol.phys.vof_alpha.as_deref().ok_or_else(|| {
        err(
            diag::MONITOR_FIELD,
            "monitor",
            format!("[[monitor]] {}: no volume fraction in this state", m.name),
        )
    })?;
    Ok(Some(
        m.cells
            .iter()
            .map(|&c| if p == 0 { a[c] } else { 1.0 - a[c] }.clamp(0.0, 1.0))
            .collect(),
    ))
}

/// The values of `field` in the cells `cells`.
fn cell_values(
    sol: &Solution,
    field: &str,
    cells: &[usize],
    offsets: Option<&[f64]>,
) -> Result<Vec<f64>> {
    Ok(match field {
        "pressure" => cells
            .iter()
            .map(|&c| sol.p[c] + offsets.map_or(0.0, |o| o[c]))
            .collect(),
        "velocity_x" | "velocity_y" | "velocity_z" | "speed" => cells
            .iter()
            .map(|&c| {
                let u = sol.u.get(c);
                match field {
                    "velocity_x" => u[0],
                    "velocity_y" => u[1],
                    "velocity_z" => u[2],
                    _ => norm(u),
                }
            })
            .collect(),
        s => {
            let st = scalar(sol, s)?;
            cells.iter().map(|&c| st.phi[c]).collect()
        }
    })
}

/// The columns of `monitors.csv` after the index columns.
pub fn column_count(case: &FlowCase) -> usize {
    case.monitors
        .iter()
        .map(|m| match (quantity_of(m), m.parts) {
            ("force", true) => 9,
            ("force", false) => 3,
            _ => 1,
        })
        .sum()
}

/// The rows of `monitors.csv` in a run of `steps` outer iterations
/// (steady) or time steps (transient).
pub fn rows(case: &FlowCase, steps: usize) -> usize {
    let every = match (case.monitors_cadence.every, case.time.is_some()) {
        (0, false) => 1,
        (0, true) => case.output.monitor_every.max(1),
        (n, _) => n,
    };
    steps / every + 1
}

/// The entry of `monitors.csv` in the outputs block of the log: the
/// monitors and the size for a run of `steps`; `None` without monitors.
pub fn output_line(case: &FlowCase, steps: usize) -> Option<String> {
    if case.monitors.is_empty() {
        return None;
    }
    let rows = rows(case, steps);
    let cols = column_count(case);
    let bytes = rows * (12 + 16 * cols) + 400 + 120 * cols;
    Some(format!(
        "{} monitor(s), {cols} columns, up to {rows} rows, about {} kB",
        case.monitors.len(),
        bytes.div_ceil(1000)
    ))
}

/// The lines of `--check` and the run's summary: the monitors with their
/// unit, and the estimated size of `monitors.csv` for `rows` rows.
pub fn check_lines(case: &FlowCase, rows: usize) -> Vec<String> {
    if case.monitors.is_empty() {
        return Vec::new();
    }
    let cols = column_count(case);
    let mut out = Vec::new();
    for m in &case.monitors {
        out.push(format!("monitor {} ({})", m.name, quantity_of(m)));
    }
    let bytes = rows * (12 + 16 * cols) + 400 + 120 * cols;
    out.push(format!(
        "monitors.csv: {cols} columns, about {} kB for {rows} rows",
        bytes.div_ceil(1000)
    ));
    out
}
