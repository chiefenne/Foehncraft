//! `radiation.enclosure`: the radiation of a gas with prescribed
//! temperature and H₂O/CO₂ fields in a box between grey walls, solved with
//! several gas models side by side (one grey gas, the published WSGG sets,
//! FSCK and SLW look-up tables), with probes against reference values: the
//! benchmark enclosures of the non-grey gas models (RA4).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::expr::{self, Env, Scalar, Vars};
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_radiation::enclosure::{EnclosureGases, GasModel, RayBox, grey_gases};
use foehncraft_radiation::kdist_table::KdistTable;
use foehncraft_radiation::wsgg::{self, Mixture, Sum};
use foehncraft_radiation::{Domain, Settings, Wall};
use rayon::prelude::*;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

fn bad(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::RAD_ENCLOSURE, msg.into()).key("enclosure"))
}

/// The sides of the box, in the order of `walls`.
const SIDES: [&str; 6] = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"];

/// A wall of the enclosure.
#[derive(Debug, Clone, Copy, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EnclosureWall {
    /// Temperature (K); 0 for a cold wall that emits nothing.
    #[serde(default)]
    pub temperature: f64,
    /// Grey emissivity (1 black).
    #[serde(default = "unit")]
    pub emissivity: f64,
}

fn unit() -> f64 {
    1.0
}
fn atm() -> f64 {
    wsgg::ATM
}
fn zero() -> Scalar {
    Scalar::Number(0.0)
}
fn bundles() -> u64 {
    4_000_000
}
fn directions() -> usize {
    40
}
fn batches() -> u32 {
    16
}

/// A gas model to solve the enclosure with.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelSpec {
    /// Name in the results.
    pub name: String,
    /// `wsgg`: the name of a published set (`bordbar2014`, `bordbar2021`,
    /// `ehlme2025`, `ehlme2025_h2o`, `ehlme2025_co2`), at the mixture of
    /// each cell.
    #[serde(default)]
    pub wsgg: Option<String>,
    /// An FSCK or SLW look-up table of `radiation.lbl`, relative to the
    /// case file.
    #[serde(default)]
    pub table: Option<PathBuf>,
    /// One grey gas of this absorption coefficient (1/m).
    #[serde(default)]
    pub grey: Option<f64>,
    /// `table`: look a mixture richer than the table up diluted at the same
    /// ratio of the species and scale κ back in proportion, instead of
    /// clamping it to the edge of the table.
    #[serde(default)]
    pub dilute: bool,
}

/// A value to report, and to compare with a reference.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ProbeSpec {
    /// Name in the results.
    pub name: String,
    /// The point (m): the cell with the nearest centre, or with `side` the
    /// wall face with the nearest centre.
    pub point: [f64; 3],
    /// A side of the box (`xmin` … `zmax`): the heat flux absorbed by the
    /// wall there (W/m²). Without it the radiative source, absorbed minus
    /// emitted (W/m³).
    #[serde(default)]
    pub side: Option<String>,
    /// The reference value, in the same unit.
    #[serde(default)]
    pub reference: Option<f64>,
}

/// A line of points to report into `lines.csv`: the mean over the cell or
/// wall face that holds each point.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LineSpec {
    /// Name in the results.
    pub name: String,
    /// First point (m).
    pub from: [f64; 3],
    /// Last point (m).
    pub to: [f64; 3],
    /// Number of points, evenly spaced from the first to the last (≥ 2).
    pub points: usize,
    /// A side of the box: the incident flux on the wall (W/m²); without it
    /// the radiative source (W/m³).
    #[serde(default)]
    pub side: Option<String>,
}

/// The `[enclosure]` table.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EnclosureSpec {
    /// Side lengths (m), the box starts at the origin.
    pub size: [f64; 3],
    /// Cells per direction. One cell in z is a two-dimensional enclosure:
    /// its z sides are mirrors.
    pub cells: [usize; 3],
    /// Gas temperature (K): a number or an expression of x, y, z.
    pub temperature: Scalar,
    /// Mole fraction of H₂O: a number or an expression.
    #[serde(default = "zero")]
    pub x_h2o: Scalar,
    /// Mole fraction of CO₂: a number or an expression.
    #[serde(default = "zero")]
    pub x_co2: Scalar,
    /// Total pressure (Pa).
    #[serde(default = "atm")]
    pub pressure: f64,
    /// The walls.
    pub wall: EnclosureWall,
    /// Walls of single sides that differ (`xmin`, `xmax`, …).
    #[serde(default)]
    pub sides: BTreeMap<String, EnclosureWall>,
    /// Monte Carlo bundles of each model.
    #[serde(default = "bundles")]
    pub bundles: u64,
    /// Batches of the standard errors.
    #[serde(default = "batches")]
    pub batches: u32,
    /// The gas models.
    pub model: Vec<ModelSpec>,
    /// Probes.
    #[serde(default)]
    pub probe: Vec<ProbeSpec>,
    /// Lines of points, solved along rays (black walls only).
    #[serde(default)]
    pub line: Vec<LineSpec>,
    /// Polar directions of a hemisphere of the rays (four times as many
    /// azimuths). With black walls the probes and lines are solved along
    /// rays, without noise, beside the Monte Carlo solution; 0: no rays.
    #[serde(default = "directions")]
    pub directions: usize,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct CaseFile {
    #[serde(default)]
    constants: BTreeMap<String, Scalar>,
    enclosure: EnclosureSpec,
}

/// Input of `radiation.enclosure`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EnclosureInput {
    /// The case file (TOML with `[enclosure]` and optional `[constants]`).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

impl EnclosureInput {
    fn dir(&self) -> PathBuf {
        self.out.clone().unwrap_or_else(|| {
            PathBuf::from("output").join(
                self.case
                    .file_stem()
                    .map_or("enclosure".into(), |s| s.to_string_lossy().into_owned()),
            )
        })
    }
}

/// A probe of one model.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ProbeOut {
    /// Name.
    pub name: String,
    /// `W/m²` (wall flux) or `W/m³` (source).
    pub unit: &'static str,
    /// Centre of the cell or face (m).
    pub at: [f64; 3],
    /// The mean over the cell or face along rays (black walls), else the
    /// Monte Carlo value.
    pub value: f64,
    /// The Monte Carlo value (the mean over the cell or face).
    pub monte_carlo: f64,
    /// Its standard error.
    pub error: f64,
    /// The reference value.
    pub reference: Option<f64>,
    /// Relative deviation of `value` from the reference.
    pub deviation: Option<f64>,
}

impl LineSpec {
    fn at(&self, i: usize) -> [f64; 3] {
        let f = i as f64 / (self.points - 1) as f64;
        std::array::from_fn(|k| self.from[k] + f * (self.to[k] - self.from[k]))
    }
}

/// The result of one model.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ModelOut {
    /// Name.
    pub name: String,
    /// The model and its source.
    pub source: String,
    /// Grey gases, with the transparent one.
    pub gases: usize,
    /// Look-ups clamped to the edge of a table.
    pub clamped: u64,
    /// Cells looked up diluted.
    pub diluted: u64,
    /// Power emitted by the gas (W).
    pub emitted: f64,
    /// Net power from the gas into the walls (W).
    pub wall_net: f64,
    /// The energy account closes exactly.
    pub closed: bool,
    /// The probes.
    pub probes: Vec<ProbeOut>,
    /// Wall time (s).
    pub seconds: f64,
}

/// Output of `radiation.enclosure`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct EnclosureOutput {
    /// `foehncraft.enclosure`.
    pub format: &'static str,
    /// Cells of the enclosure.
    pub cells: usize,
    /// Smallest and largest gas temperature (K).
    pub temperature: [f64; 2],
    /// The models.
    pub models: Vec<ModelOut>,
    /// Files written.
    pub files: Vec<PathBuf>,
    /// Wall time (s).
    pub seconds: f64,
}

/// `radiation.enclosure`.
pub struct Enclosure;

impl Tool for Enclosure {
    const ID: &'static str = "radiation.enclosure";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Radiation of a gas with prescribed temperature and H2O/CO2 fields (numbers or expressions) in a 2D or 3D box between grey walls, solved by Monte Carlo with several gas models side by side: one grey gas, the published WSGG sets, FSCK and SLW look-up tables; probes of the wall flux and the radiative source against reference values (the benchmark enclosures of the non-grey gas models, RA4); with black walls the probes and lines are also solved along rays, without noise; writes `enclosure.json`, `cells.csv`, `walls.csv` and `lines.csv`.";
    const CATEGORY: Category = Category::Radiation;
    const ACTION: Action = Action::StartRun;
    type Input = EnclosureInput;
    type Output = EnclosureOutput;

    fn effects(a: &EnclosureInput, _ctx: &mut Ctx<'_>) -> Result<Effects> {
        Ok(Effects {
            writes: vec![a.dir()],
            ..Default::default()
        })
    }

    fn call(a: EnclosureInput, ctx: &mut Ctx<'_>) -> Result<EnclosureOutput> {
        ctx.roots.check_read(&a.case, "the enclosure case")?;
        let text = std::fs::read_to_string(&a.case)
            .map_err(|e| bad(format!("cannot read {}: {e}", a.case.display())))?;
        let case: CaseFile =
            toml::from_str(&text).map_err(|e| bad(format!("{}: {e}", a.case.display())))?;
        let base = a.case.parent().unwrap_or(Path::new(".")).to_path_buf();
        let dir = a.dir();
        ctx.roots.check_write(&dir)?;
        run(&case, &base, &dir, ctx)
    }
}

/// What a model entry names, read and checked.
enum Loaded {
    Grey(f64),
    Wsgg(Box<wsgg::Model>),
    Table(Box<KdistTable>, bool),
}

fn load(m: &ModelSpec, base: &Path, mix: &[Mixture], ctx: &Ctx<'_>) -> Result<(Loaded, String)> {
    let given = [m.wsgg.is_some(), m.table.is_some(), m.grey.is_some()];
    if given.iter().filter(|g| **g).count() != 1 {
        return Err(bad(format!(
            "model `{}`: one of wsgg, table and grey",
            m.name
        )));
    }
    if m.dilute && m.table.is_none() {
        return Err(bad(format!("model `{}`: dilute is for a table", m.name)));
    }
    if let Some(k) = m.grey {
        if !(k.is_finite() && k >= 0.0) {
            return Err(bad(format!("model `{}`: grey ≥ 0 (1/m)", m.name)));
        }
        return Ok((Loaded::Grey(k), format!("grey gas, {k} 1/m")));
    }
    if let Some(set) = &m.wsgg {
        // a set of one gas is refused where any cell holds the other
        let richest = Mixture {
            x_h2o: mix.iter().fold(0.0, |a, c| a.max(c.x_h2o)),
            x_co2: mix.iter().fold(0.0, |a, c| a.max(c.x_co2)),
            pressure: mix[0].pressure,
        };
        let model =
            wsgg::select(set, &richest).map_err(|e| bad(format!("model `{}`: {e}", m.name)))?;
        let source = format!("WSGG {set}: {}", model.source);
        return Ok((Loaded::Wsgg(Box::new(model)), source));
    }
    let file = base.join(m.table.as_deref().unwrap_or(Path::new("")));
    ctx.roots.check_read(&file, "the look-up table")?;
    let text = std::fs::read_to_string(&file)
        .map_err(|e| bad(format!("cannot read {}: {e}", file.display())))?;
    let table = KdistTable::from_json(&text)
        .map_err(|e| bad(format!("model `{}`: {}: {e}", m.name, file.display())))?;
    if (table.pressure / mix[0].pressure - 1.0).abs() > 0.01 {
        return Err(bad(format!(
            "model `{}`: the table is for {} Pa, the gas is at {} Pa",
            m.name, table.pressure, mix[0].pressure
        )));
    }
    for (name, x) in [
        ("H2O", mix.iter().fold(0.0f64, |a, c| a.max(c.x_h2o))),
        ("CO2", mix.iter().fold(0.0f64, |a, c| a.max(c.x_co2))),
    ] {
        if x > 0.0 && !table.species.iter().any(|s| s == name) {
            return Err(bad(format!(
                "model `{}`: the gas holds {name}, the table does not",
                m.name
            )));
        }
    }
    let source = format!(
        "{} table {}: {}",
        table.model,
        file.file_name()
            .map_or(String::new(), |f| f.to_string_lossy().into_owned()),
        table.provenance
    );
    Ok((Loaded::Table(Box::new(table), m.dilute), source))
}

/// The enclosure on its mesh.
struct Setup {
    mesh: Mesh,
    geo: Geometry,
    t: Vec<f64>,
    mix: Vec<Mixture>,
    walls: Vec<Wall>,
    /// Side of every boundary face.
    side: Vec<usize>,
    /// Area of every boundary face (m²).
    area: Vec<f64>,
}

fn setup(case: &CaseFile) -> Result<Setup> {
    let e = &case.enclosure;
    if e.size.iter().any(|s| !(s.is_finite() && *s > 0.0)) || e.cells.contains(&0) {
        return Err(bad("size > 0 and at least one cell per direction"));
    }
    if !(e.pressure.is_finite() && e.pressure > 0.0) {
        return Err(bad("pressure > 0 (Pa, absolute)"));
    }
    let two_d = e.cells[2] == 1;
    let mut spec = BoxSpec::new(Kind::Hex, if two_d { 2 } else { 3 }, e.cells);
    spec.upper = e.size;
    let mesh = spec.generate().map_err(|e| bad(e.to_string()))?;
    let geo = Geometry::compute(&mesh);
    let env = Env::new(&case.constants, &BTreeMap::new())?;
    let field = |s: &Scalar, key: &str| -> Result<Vec<f64>> {
        let v = expr::value(s, &env, Vars::SPACE, &format!("enclosure.{key}"))?;
        Ok((0..mesh.n_cells)
            .map(|c| v.at(geo.cell_centroid[c], 0.0))
            .collect())
    };
    let t = field(&e.temperature, "temperature")?;
    let h2o = field(&e.x_h2o, "x_h2o")?;
    let co2 = field(&e.x_co2, "x_co2")?;
    if let Some(c) = t.iter().position(|t| !(t.is_finite() && *t > 0.0)) {
        return Err(bad(format!(
            "temperature {} K at {:?}: must be > 0",
            t[c], geo.cell_centroid[c]
        )));
    }
    if let Some(c) =
        (0..mesh.n_cells).find(|&c| !(h2o[c] >= 0.0 && co2[c] >= 0.0 && h2o[c] + co2[c] <= 1.0))
    {
        return Err(bad(format!(
            "mole fractions {} (H2O) and {} (CO2) at {:?}: ≥ 0, their sum ≤ 1",
            h2o[c], co2[c], geo.cell_centroid[c]
        )));
    }
    if let Some(k) = e.sides.keys().find(|k| !SIDES.contains(&k.as_str())) {
        return Err(bad(format!(
            "sides.{k}: the sides are {}",
            SIDES.join(", ")
        )));
    }
    for w in e.sides.values().chain([&e.wall]) {
        if !((0.0..=1.0).contains(&w.emissivity) && w.temperature.is_finite())
            || w.temperature < 0.0
        {
            return Err(bad("walls: temperature ≥ 0 (K), emissivity in [0, 1]"));
        }
    }
    let first = mesh.n_interior_faces();
    let mut side = vec![0; mesh.n_faces() - first];
    for b in &mesh.boundaries {
        let s = SIDES
            .iter()
            .position(|s| *s == b.name)
            .ok_or_else(|| bad(format!("unexpected boundary `{}`", b.name)))?;
        for f in b.range() {
            side[f - first] = s;
        }
    }
    let walls = side
        .iter()
        .map(|&s| {
            if two_d && s >= 4 {
                return Wall::mirror();
            }
            let w = e.sides.get(SIDES[s]).unwrap_or(&e.wall);
            Wall::grey(w.emissivity, w.temperature)
        })
        .collect();
    let area = (first..mesh.n_faces())
        .map(|f| {
            let a = geo.face_area[f];
            (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
        })
        .collect();
    let mix = h2o
        .into_iter()
        .zip(co2)
        .map(|(x_h2o, x_co2)| Mixture {
            x_h2o,
            x_co2,
            pressure: e.pressure,
        })
        .collect();
    Ok(Setup {
        mesh,
        geo,
        t,
        mix,
        walls,
        side,
        area,
    })
}

fn nearest(points: impl Iterator<Item = (usize, [f64; 3])>, p: [f64; 3]) -> Option<usize> {
    let d = |x: &[f64; 3]| (0..3).map(|k| (x[k] - p[k]).powi(2)).sum::<f64>();
    points
        .min_by(|a, b| d(&a.1).total_cmp(&d(&b.1)))
        .map(|p| p.0)
}

/// Where a probe reads: a cell, or a boundary face.
#[derive(Clone, Copy)]
enum Spot {
    Cell(usize),
    Face(usize),
}

/// Solves along rays: the mean source of the cell, or the mean flux into the
/// face of a black wall, that holds a point.
struct Rays<'a> {
    rb: RayBox<'a>,
    n: usize,
}

impl Rays<'_> {
    fn incident(&self, side: usize, p: [f64; 3]) -> f64 {
        self.rb.face_incident(side, p, self.n)
    }
    fn source(&self, p: [f64; 3]) -> f64 {
        self.rb.cell_source(p, self.n)
    }
}

/// The ray solution of a model, `None` with a grey wall or without
/// directions.
fn rays<'a>(
    e: &EnclosureSpec,
    s: &'a Setup,
    g: &'a EnclosureGases,
    order: &'a Order,
) -> Option<Rays<'a>> {
    let two_d = e.cells[2] == 1;
    let sides = if two_d { 4 } else { 6 };
    let wall = |k: usize| e.sides.get(SIDES[k]).unwrap_or(&e.wall);
    if e.directions == 0 || (0..sides).any(|k| wall(k).emissivity < 1.0) {
        return None;
    }
    // the weights of a wall: those of its first face (black walls take the
    // mixture of the cell in front only through the ratio of a WSGG set)
    let weight = |k: usize| -> Vec<f64> {
        let f = s.side.iter().position(|&x| x == k);
        g.gases
            .iter()
            .map(|g| f.map_or(0.0, |f| g.face_weight[f]))
            .collect()
    };
    Some(Rays {
        rb: RayBox {
            size: e.size,
            cells: e.cells,
            gases: &order.gases,
            temperature: &order.temperature,
            walls: std::array::from_fn(|k| wall(k).temperature),
            wall_weight: (0..6).map(weight).collect(),
        },
        n: e.directions,
    })
}

/// The fields of a model in the cell order of [`RayBox`].
struct Order {
    gases: Vec<foehncraft_radiation::wsgg::GreyGas>,
    temperature: Vec<f64>,
}

impl Order {
    fn new(e: &EnclosureSpec, s: &Setup, g: &EnclosureGases) -> Self {
        let mut at = vec![0; s.mesh.n_cells];
        for (c, p) in s.geo.cell_centroid.iter().enumerate() {
            let i: [usize; 3] = std::array::from_fn(|k| {
                let h = e.size[k] / e.cells[k] as f64;
                ((p[k] / h).max(0.0) as usize).min(e.cells[k] - 1)
            });
            at[i[0] + e.cells[0] * (i[1] + e.cells[1] * i[2])] = c;
        }
        let pick = |v: &[f64]| at.iter().map(|&c| v[c]).collect::<Vec<_>>();
        Self {
            gases: g
                .gases
                .iter()
                .map(|g| foehncraft_radiation::wsgg::GreyGas {
                    kappa: pick(&g.kappa),
                    cell_weight: pick(&g.cell_weight),
                    face_weight: Vec::new(),
                })
                .collect(),
            temperature: pick(&s.t),
        }
    }
}

/// The side a probe or line names.
fn side_of(name: &str, what: &str, two_d: bool) -> Result<usize> {
    SIDES
        .iter()
        .position(|x| *x == name)
        .filter(|k| !(two_d && *k >= 4))
        .ok_or_else(|| bad(format!("{what}: no wall `{name}`")))
}

fn spot(p: &ProbeSpec, s: &Setup, two_d: bool) -> Result<Spot> {
    let first = s.mesh.n_interior_faces();
    let Some(name) = &p.side else {
        return nearest(
            (0..s.mesh.n_cells).map(|c| (c, s.geo.cell_centroid[c])),
            p.point,
        )
        .map(Spot::Cell)
        .ok_or_else(|| bad("no cells"));
    };
    let k = side_of(name, &format!("probe `{}`", p.name), two_d)?;
    nearest(
        (0..s.side.len())
            .filter(|&f| s.side[f] == k)
            .map(|f| (f, s.geo.face_centroid[first + f])),
        p.point,
    )
    .map(Spot::Face)
    .ok_or_else(|| bad(format!("probe `{}`: no face", p.name)))
}

fn run(case: &CaseFile, base: &Path, dir: &Path, ctx: &mut Ctx<'_>) -> Result<EnclosureOutput> {
    let t0 = Instant::now();
    let e = &case.enclosure;
    if e.model.is_empty() {
        return Err(bad("at least one [[enclosure.model]]"));
    }
    if e.batches < 2 || e.bundles < u64::from(e.batches) {
        return Err(bad("at least 2 batches and one bundle per batch"));
    }
    let s = setup(case)?;
    let two_d = e.cells[2] == 1;
    let first = s.mesh.n_interior_faces();
    let spots: Vec<Spot> = e
        .probe
        .iter()
        .map(|p| spot(p, &s, two_d))
        .collect::<Result<_>>()?;
    let line_side: Vec<Option<usize>> = e
        .line
        .iter()
        .map(|l| {
            let what = format!("line `{}`", l.name);
            let inside = |p: &[f64; 3]| (0..3).all(|k| p[k] >= 0.0 && p[k] <= e.size[k]);
            if l.points < 2 || !inside(&l.from) || !inside(&l.to) {
                return Err(bad(format!("{what}: at least 2 points inside the box")));
            }
            l.side
                .as_ref()
                .map(|n| side_of(n, &what, two_d))
                .transpose()
        })
        .collect::<Result<_>>()?;
    // read every model before the first run
    let loaded: Vec<(Loaded, String)> = e
        .model
        .iter()
        .map(|m| load(m, base, &s.mix, ctx))
        .collect::<Result<_>>()?;
    let face_t: Vec<f64> = s.walls.iter().map(|w| w.temperature).collect();
    let face_cell: Vec<usize> = (first..s.mesh.n_faces())
        .map(|f| s.mesh.owner[f] as usize)
        .collect();
    let range =
        s.t.iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, &t| {
                [r[0].min(t), r[1].max(t)]
            });
    ctx.line(&format!(
        "enclosure: {} cells, gas {:.0} to {:.0} K, {} models of {} bundles",
        s.mesh.n_cells,
        range[0],
        range[1],
        e.model.len(),
        e.bundles
    ));
    let dom = Domain::whole(&s.mesh, &s.geo);
    let mut models = Vec::new();
    let mut sums: Vec<Sum> = Vec::new();
    let mut lines: Vec<Vec<f64>> = Vec::new();
    for (m, (l, source)) in e.model.iter().zip(&loaded) {
        let t1 = Instant::now();
        let gas = match l {
            Loaded::Grey(k) => GasModel::Grey(*k),
            Loaded::Wsgg(w) => GasModel::Wsgg(w),
            Loaded::Table(t, dilute) => GasModel::Table {
                table: t,
                dilute: *dilute,
            },
        };
        let g = grey_gases(gas, &s.t, &s.mix, &face_t, &face_cell)?;
        let sum = wsgg::solve_grey_sum(
            &dom,
            &s.t,
            &s.walls,
            &g.gases,
            &Settings {
                bundles: e.bundles,
                batches: e.batches,
                ..Settings::default()
            },
        )?;
        let order = Order::new(e, &s, &g);
        let ray = rays(e, &s, &g, &order);
        let probes: Vec<ProbeOut> = e
            .probe
            .par_iter()
            .zip(&spots)
            .map(|(p, spot)| {
                let (unit, at, monte_carlo, error, exact) = match *spot {
                    Spot::Cell(c) => (
                        "W/m³",
                        s.geo.cell_centroid[c],
                        (sum.absorbed[c] - sum.emitted[c]) / s.geo.cell_volume[c],
                        sum.source_error[c],
                        ray.as_ref().map(|r| r.source(s.geo.cell_centroid[c])),
                    ),
                    Spot::Face(f) => (
                        "W/m²",
                        s.geo.face_centroid[first + f],
                        sum.wall_absorbed[f] / s.area[f],
                        sum.wall_net_error[f],
                        ray.as_ref()
                            .map(|r| r.incident(s.side[f], s.geo.face_centroid[first + f])),
                    ),
                };
                let value = exact.unwrap_or(monte_carlo);
                ProbeOut {
                    name: p.name.clone(),
                    unit,
                    at,
                    value,
                    monte_carlo,
                    error,
                    reference: p.reference,
                    deviation: p.reference.filter(|r| *r != 0.0).map(|r| value / r - 1.0),
                }
            })
            .collect();
        ctx.line(&format!(
            "{}: {} grey gases, {:.1} s{}",
            m.name,
            g.gases.len(),
            t1.elapsed().as_secs_f64(),
            if g.clamped > 0 {
                format!(", {} look-ups clamped", g.clamped)
            } else {
                String::new()
            }
        ));
        for p in &probes {
            ctx.line(&format!(
                "  {:<20} {:>12.4e} {} (Monte Carlo {:.4e} ± {:.1e}){}",
                p.name,
                p.value,
                p.unit,
                p.monte_carlo,
                p.error,
                p.deviation.map_or(String::new(), |d| format!(
                    "  reference {:.4e}, {:+.1} %",
                    p.reference.unwrap_or(0.0),
                    100.0 * d
                ))
            ));
        }
        if let Some(r) = &ray {
            for (l, k) in e.line.iter().zip(&line_side) {
                let v: Vec<f64> = (0..l.points)
                    .into_par_iter()
                    .map(|i| {
                        let p = l.at(i);
                        k.map_or_else(|| r.source(p), |k| r.incident(k, p))
                    })
                    .collect();
                lines.push(v);
            }
        }
        models.push(ModelOut {
            name: m.name.clone(),
            source: source.clone(),
            gases: g.gases.len(),
            clamped: g.clamped,
            diluted: g.diluted,
            emitted: sum.emitted.iter().sum(),
            wall_net: sum.wall_absorbed.iter().sum::<f64>() - sum.wall_emitted.iter().sum::<f64>(),
            closed: sum.closed,
            probes,
            seconds: t1.elapsed().as_secs_f64(),
        });
        sums.push(sum);
    }
    std::fs::create_dir_all(dir)?;
    let mut files = vec![dir.join("cells.csv"), dir.join("walls.csv")];
    std::fs::write(&files[0], cells_csv(&s, &e.model, &sums))?;
    std::fs::write(&files[1], walls_csv(&s, &e.model, &sums, two_d))?;
    if !lines.is_empty() {
        let f = dir.join("lines.csv");
        std::fs::write(&f, lines_csv(e, &lines))?;
        files.push(f);
    }
    let json = dir.join("enclosure.json");
    files.push(json.clone());
    let out = EnclosureOutput {
        format: "foehncraft.enclosure",
        cells: s.mesh.n_cells,
        temperature: range,
        models,
        files: files.clone(),
        seconds: t0.elapsed().as_secs_f64(),
    };
    std::fs::write(&json, serde_json::to_string_pretty(&out)?)?;
    Ok(out)
}

/// One row per cell: centre, fields, and per model the source and its error.
fn cells_csv(s: &Setup, models: &[ModelSpec], sums: &[Sum]) -> String {
    let mut o = String::from("x,y,z,temperature,x_h2o,x_co2");
    for m in models {
        let _ = write!(o, ",source {0},source error {0}", m.name);
    }
    o.push('\n');
    for c in 0..s.mesh.n_cells {
        let p = s.geo.cell_centroid[c];
        let _ = write!(
            o,
            "{:.6},{:.6},{:.6},{:.4},{:.6},{:.6}",
            p[0], p[1], p[2], s.t[c], s.mix[c].x_h2o, s.mix[c].x_co2
        );
        for r in sums {
            let _ = write!(
                o,
                ",{:.6e},{:.3e}",
                (r.absorbed[c] - r.emitted[c]) / s.geo.cell_volume[c],
                r.source_error[c]
            );
        }
        o.push('\n');
    }
    o
}

/// One row per wall face: side, centre, and per model the incident flux,
/// the net flux into the wall and its error.
fn walls_csv(s: &Setup, models: &[ModelSpec], sums: &[Sum], two_d: bool) -> String {
    let mut o = String::from("side,x,y,z");
    for m in models {
        let _ = write!(o, ",incident {0},net {0},net error {0}", m.name);
    }
    o.push('\n');
    let first = s.mesh.n_interior_faces();
    for f in 0..s.side.len() {
        if two_d && s.side[f] >= 4 {
            continue;
        }
        let p = s.geo.face_centroid[first + f];
        let _ = write!(
            o,
            "{},{:.6},{:.6},{:.6}",
            SIDES[s.side[f]], p[0], p[1], p[2]
        );
        for r in sums {
            let _ = write!(
                o,
                ",{:.6e},{:.6e},{:.3e}",
                r.wall_incident[f],
                (r.wall_absorbed[f] - r.wall_emitted[f]) / s.area[f],
                r.wall_net_error[f]
            );
        }
        o.push('\n');
    }
    o
}

/// One row per point of every line, a column per model.
fn lines_csv(e: &EnclosureSpec, lines: &[Vec<f64>]) -> String {
    let mut o = String::from("line,x,y,z");
    for m in &e.model {
        let _ = write!(o, ",{}", m.name);
    }
    o.push('\n');
    for (l, spec) in e.line.iter().enumerate() {
        for i in 0..spec.points {
            let p = spec.at(i);
            let _ = write!(o, "{},{:.6},{:.6},{:.6}", spec.name, p[0], p[1], p[2]);
            // the lines of a model follow each other, model after model
            for of_model in lines.chunks(e.line.len()) {
                let _ = write!(o, ",{:.6e}", of_model[l][i]);
            }
            o.push('\n');
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use crate::{Ctx, call};
    use foehncraft_flow::engine::BuildInfo;
    use serde_json::json;
    use std::path::PathBuf;

    /// A small enclosure of two models: `edit` changes the text of the case.
    fn case(name: &str, edit: impl Fn(String) -> String) -> (PathBuf, PathBuf) {
        let dir =
            std::env::temp_dir().join(format!("foehn-enclosure-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let table = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../examples/cases/radiation/hitran_h2o_fsck.json")
            .canonicalize()
            .unwrap();
        std::fs::copy(table, dir.join("steam.json")).unwrap();
        let text = r#"
[constants]
hot = 1000.0
[enclosure]
size = [1.0, 0.5, 0.1]
cells = [8, 4, 1]
temperature = "hot"
x_h2o = 0.2
wall = { temperature = 300.0 }
bundles = 100000
directions = 12
[[enclosure.model]]
name = "WSGG"
wsgg = "ehlme2025_h2o"
[[enclosure.model]]
name = "FSCK"
table = "steam.json"
[[enclosure.probe]]
name = "top"
point = [0.5, 0.5, 0.05]
side = "ymax"
reference = 10640.0
[[enclosure.probe]]
name = "middle"
point = [0.5, 0.25, 0.05]
[[enclosure.line]]
name = "axis"
from = [0.0625, 0.3, 0.05]
to = [0.9375, 0.3, 0.05]
points = 8
"#;
        let file = dir.join("case.toml");
        std::fs::write(&file, edit(text.to_owned())).unwrap();
        (dir, file)
    }

    #[test]
    fn a_small_enclosure_writes_its_results() {
        let (dir, file) = case("run", |t| t);
        let mut ctx = Ctx::new(BuildInfo::default());
        let out = dir.join("out");
        let r = call(
            "radiation.enclosure",
            json!({"case": file, "out": out}),
            &mut ctx,
        );
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        let models = r.result["models"].as_array().unwrap();
        assert_eq!(models.len(), 2);
        for m in models {
            assert_eq!(m["closed"], true);
            assert_eq!(m["clamped"], 0);
            for p in m["probes"].as_array().unwrap() {
                let v = |k: &str| p[k].as_f64().unwrap();
                let d = (v("value") - v("monte_carlo")).abs();
                assert!(d < 5.0 * v("error"), "{p}");
            }
            assert!(m["probes"][0]["deviation"].is_number());
            assert!(m["probes"][1]["deviation"].is_null());
        }
        let rows = |f: &str| {
            std::fs::read_to_string(out.join(f))
                .unwrap()
                .lines()
                .count()
        };
        assert_eq!(rows("cells.csv"), 1 + 32);
        assert_eq!(rows("walls.csv"), 1 + 24);
        assert_eq!(rows("lines.csv"), 1 + 8);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn broken_cases_end_in_rad011() {
        for (i, (from, to)) in [
            ("cells = [8, 4, 1]", "cells = [8, 0, 1]"),
            ("temperature = \"hot\"", "temperature = \"hot - 2000\""),
            ("x_h2o = 0.2", "x_h2o = 1.2"),
            ("x_h2o = 0.2", "x_h2o = 0.2\nx_co2 = 0.1"),
            ("x_h2o = 0.2", "x_h2o = 0.2\npressure = 2e5"),
            ("wsgg = \"ehlme2025_h2o\"", "wsgg = \"nobody\""),
            (
                "wsgg = \"ehlme2025_h2o\"",
                "wsgg = \"bordbar2014\"\ngrey = 1.0",
            ),
            ("wsgg = \"ehlme2025_h2o\"", "grey = -1.0"),
            ("wsgg = \"ehlme2025_h2o\"", "grey = 1.0\ndilute = true"),
            ("table = \"steam.json\"", "table = \"missing.json\""),
            ("side = \"ymax\"", "side = \"zmax\""),
            ("side = \"ymax\"", "side = \"roof\""),
            ("points = 8", "points = 1"),
            ("to = [0.9375, 0.3, 0.05]", "to = [2.0, 0.3, 0.05]"),
            ("bundles = 100000", "bundles = 1"),
            (
                "wall = { temperature = 300.0 }",
                "wall = { temperature = 300.0, emissivity = 1.5 }",
            ),
            ("[constants]", "[constants"),
        ]
        .into_iter()
        .enumerate()
        {
            let (dir, file) = case(&format!("bad{i}"), |t| {
                assert!(t.contains(from), "{from}");
                t.replacen(from, to, 1)
            });
            let mut ctx = Ctx::new(BuildInfo::default());
            let r = call(
                "radiation.enclosure",
                json!({"case": file, "out": dir.join("out")}),
                &mut ctx,
            );
            assert_eq!(r.status, "error", "{to}");
            assert_eq!(r.diagnostics[0].code, "RAD011", "{to}");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}
