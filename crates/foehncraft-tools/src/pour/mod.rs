//! `pour.plan`, `pour.run` and `pour.report`: one file for a pour, solved by
//! particles or by the volume of fluid, and one report (step 42, PO1).

mod file;
mod measure;
mod write;

pub use file::{FORMAT, Plan, PourFile, Solver};
pub use measure::{Piece, Row, measure};

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use measure::{Columns, frames};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

fn error(what: impl std::fmt::Display) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::POUR_FILE, what.to_string()))
}

fn bad<T>(what: impl std::fmt::Display) -> Result<T> {
    Err(error(what))
}

/// Input of `pour.plan` and `pour.run`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PourInput {
    /// The pour file (TOML, `pour_format = "pour-0.1"`).
    pub pour: PathBuf,
    /// The solvers (default: those of the file).
    #[serde(default)]
    pub solvers: Option<Vec<Solver>>,
    /// Output directory, with a folder for each solver (default
    /// `output/<name of the file>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// Input of `pour.report`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReportInput {
    /// The pour file of the runs.
    pub pour: PathBuf,
    /// The output directory of `pour.run` (default `output/<name of the
    /// file>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// A case that `pour.plan` wrote.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Planned {
    /// The solver.
    pub solver: Solver,
    /// Its case file.
    pub case: PathBuf,
    /// The folder of its run.
    pub out: PathBuf,
}

/// Output of `pour.plan`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct PlanOutput {
    /// What the flows of the nozzles give until the end (kg; in 2D per
    /// metre).
    pub mass: f64,
    /// The cases.
    pub cases: Vec<Planned>,
}

/// The report of one run.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct RunReport {
    /// The solver.
    pub solver: Solver,
    /// The folder of the run.
    pub dir: PathBuf,
    /// The liquid over time.
    pub rows: Vec<Row>,
}

/// The report of a pour, `pour.json`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Report {
    /// `foehncraft.pour-report`.
    pub format: &'static str,
    /// 1.
    pub format_version: u32,
    /// The name of the pour.
    pub pour: String,
    /// The runs.
    pub runs: Vec<RunReport>,
    /// The files written.
    pub files: Vec<PathBuf>,
}

fn read(path: &Path, ctx: &mut Ctx<'_>) -> Result<Plan> {
    ctx.roots.check_read(path, "the pour file")?;
    let plan = Plan::read(path)?;
    for f in plan.files() {
        ctx.roots.check_read(&f, "a file of the pour file")?;
    }
    Ok(plan)
}

fn folder(out: &Option<PathBuf>, plan: &Plan) -> PathBuf {
    out.clone()
        .unwrap_or_else(|| PathBuf::from("output").join(&plan.name))
}

fn write_cases(a: &PourInput, plan: &Plan, ctx: &mut Ctx<'_>) -> Result<PlanOutput> {
    let out = folder(&a.out, plan);
    ctx.roots.check_write(&out)?;
    let solvers = a.solvers.as_ref().unwrap_or(&plan.file.pour.solvers);
    // every case first: nothing is written when one of them cannot be
    let texts: Vec<(Solver, String)> = (solvers.iter())
        .map(|s| Ok((*s, plan.case(*s)?)))
        .collect::<Result<_>>()?;
    std::fs::create_dir_all(&out)?;
    let mut cases = Vec::new();
    for (solver, text) in texts {
        let case = out.join(format!("{}.toml", solver.name()));
        std::fs::write(&case, text)?;
        ctx.line(&format!("wrote {}", case.display()));
        cases.push(Planned {
            solver,
            case,
            out: out.join(solver.name()),
        });
    }
    let mass = plan.asked(plan.file.pour.end);
    ctx.line(&format!(
        "{}: the nozzles give {mass:.6e} kg in {} s",
        plan.name, plan.file.pour.end
    ));
    Ok(PlanOutput { mass, cases })
}

fn effects(a: &PourInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
    let plan = read(&a.pour, ctx)?;
    Ok(Effects {
        writes: vec![folder(&a.out, &plan)],
        ..Default::default()
    })
}

/// `pour.plan`.
pub struct PlanTool;

impl Tool for PlanTool {
    const ID: &'static str = "pour.plan";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Read a pour file (liquids, nozzles and the surface they pour onto, once for both solvers) and write the case of each solver from it: particles for `sph.run`, the volume of fluid for `flow.run`. Runs nothing.";
    const CATEGORY: Category = Category::Pour;
    const ACTION: Action = Action::WriteFiles;
    type Input = PourInput;
    type Output = PlanOutput;

    fn call(a: PourInput, ctx: &mut Ctx<'_>) -> Result<PlanOutput> {
        let plan = read(&a.pour, ctx)?;
        write_cases(&a, &plan, ctx)
    }

    fn effects(a: &PourInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        effects(a, ctx)
    }
}

/// `pour.run`.
pub struct Run;

impl Tool for Run {
    const ID: &'static str = "pour.run";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Run a pour file with particles, with the volume of fluid or with both, one after the other, and write one report of the spread, height, volume and load over time (`pour.json`, `pour.csv`).";
    const CATEGORY: Category = Category::Pour;
    const ACTION: Action = Action::StartRun;
    type Input = PourInput;
    type Output = Report;

    fn call(a: PourInput, ctx: &mut Ctx<'_>) -> Result<Report> {
        let plan = read(&a.pour, ctx)?;
        let planned = write_cases(&a, &plan, ctx)?;
        for c in &planned.cases {
            ctx.line(&format!("{}:", c.solver.name()));
            let (code, what) = match c.solver {
                Solver::Particles => {
                    let input = crate::sph::StartInput {
                        case: c.case.clone(),
                        out: Some(c.out.clone()),
                        restart: None,
                    };
                    (crate::run::<crate::sph::Run>(input, ctx)?.1, String::new())
                }
                Solver::Vof => {
                    let input = serde_json::json!({"case": c.case, "out": c.out});
                    let input = crate::input_of::<crate::flow::Run>(input)?;
                    let (s, code) = crate::run::<crate::flow::Run>(input, ctx)?;
                    (code, format!(", status {:?}", s.status))
                }
            };
            if code != 0 {
                return bad(format!(
                    "the run of {} ended with the exit code {code}{what}; its files are in {}",
                    c.solver.name(),
                    c.out.display()
                ));
            }
        }
        let solvers: Vec<Solver> = planned.cases.iter().map(|c| c.solver).collect();
        report(&plan, &folder(&a.out, &plan), &solvers, ctx)
    }

    fn effects(a: &PourInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        effects(a, ctx)
    }
}

/// `pour.report`.
pub struct ReportTool;

impl Tool for ReportTool {
    const ID: &'static str = "pour.report";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Measure the runs of a pour file again and write their report (`pour.json`, `pour.csv`): poured mass, covered area, radius, height, volume and load over time, the same way for particles and for the volume of fluid.";
    const CATEGORY: Category = Category::Pour;
    const ACTION: Action = Action::WriteFiles;
    type Input = ReportInput;
    type Output = Report;

    fn call(a: ReportInput, ctx: &mut Ctx<'_>) -> Result<Report> {
        let plan = read(&a.pour, ctx)?;
        let out = folder(&a.out, &plan);
        ctx.roots.check_read(&out, "the runs of the pour")?;
        ctx.roots.check_write(&out)?;
        let there = |s: &Solver| out.join(s.name()).join("series.json").is_file();
        let solvers: Vec<Solver> = [Solver::Particles, Solver::Vof]
            .into_iter()
            .filter(there)
            .collect();
        if solvers.is_empty() {
            return bad(format!("{}: no run of this pour", out.display()));
        }
        report(&plan, &out, &solvers, ctx)
    }

    fn effects(a: &ReportInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let plan = read(&a.pour, ctx)?;
        Ok(Effects {
            writes: vec![folder(&a.out, &plan)],
            ..Default::default()
        })
    }
}

/// The liquid of a run over time.
fn rows(plan: &Plan, solver: Solver, dir: &Path) -> Result<Vec<Row>> {
    let mut out = Vec::new();
    let mut before = f64::NEG_INFINITY;
    match solver {
        Solver::Particles => {
            let csv = Columns::read(&dir.join("sph.csv"))?;
            let down = format!("target_f{}", ["x", "y", "z"][plan.up]);
            for (t, file) in frames(dir, "particles")? {
                let mut r = measure(plan, t, &particles(plan, &file)?);
                r.poured = csv.until("poured", t)?;
                r.left = csv.until("left", t)?;
                r.load = -csv.mean(&down, before, t)?;
                before = t;
                out.push(r);
            }
        }
        Solver::Vof => {
            let monitors = Columns::read(&dir.join("monitors.csv"))?;
            let csv = Columns::read(&dir.join("vof.csv"))?;
            let density = plan.file.materials[&plan.mouths[0].material].density;
            let down = format!("load.{}", ["x", "y", "z"][plan.up]);
            let mut cells = None;
            for (t, file) in frames(dir, "fields")? {
                let mut pieces = liquid(plan, &file, &mut cells)?;
                pieces.retain(|q| !plan.in_a_tube(q.x, t));
                let mut r = measure(plan, t, &pieces);
                // the mixture that went out through the open sides, as a mass
                // and as a volume, gives the liquid in it
                let (m, v) = (monitors.sum("out_mass", t)?, monitors.sum("out_volume", t)?);
                let air = plan.file.air.density;
                r.left = (density * (m - air * v) / (density - air)).max(0.0);
                // (the tubes are full from the start)
                let held = csv.until("in_nozzles", t)? - csv.until("in_nozzles", 0.0)?
                    + csv.until("in_walls", t)?;
                r.poured = density * (csv.until("poured", t)? - held);
                r.load = -monitors.mean(&down, before, t)?;
                before = t;
                out.push(r);
            }
        }
    }
    Ok(out)
}

fn read_error(file: &Path, e: impl std::fmt::Display) -> anyhow::Error {
    error(format!("{}: {e}", file.display()))
}

/// The free particles of a file.
#[cfg(feature = "hdf5")]
fn particles(plan: &Plan, file: &Path) -> Result<Vec<Piece>> {
    let p = foehncraft_mesh::vtkhdf::read_points(file).map_err(|e| read_error(file, e))?;
    let get = |name: &str| match p.fields.get(name) {
        Some((v, 1)) => Ok(v),
        _ => Err(read_error(file, format!("no field `{name}`"))),
    };
    let (kind, volume, nozzle) = (get("kind")?, get("volume")?, get("nozzle")?);
    let root = 1.0 / plan.file.pour.dimension as f64;
    Ok((p.points.iter().enumerate())
        .filter(|(i, _)| kind[*i] == 0.0 && nozzle[*i] == 0.0)
        .map(|(i, x)| Piece {
            x: *x,
            volume: volume[i],
            side: volume[i].powf(root),
        })
        .collect())
}

/// The liquid in the cells of a file; the mesh is read once.
#[cfg(feature = "hdf5")]
fn liquid(
    plan: &Plan,
    file: &Path,
    cells: &mut Option<foehncraft_mesh::geometry::Geometry>,
) -> Result<Vec<Piece>> {
    use foehncraft_mesh::format::vtkhdf;
    let geo = match cells {
        Some(g) => g,
        None => {
            let m =
                vtkhdf::read_file(file, &Default::default()).map_err(|e| read_error(file, e))?;
            cells.insert(foehncraft_mesh::geometry::Geometry::compute(&m.mesh))
        }
    };
    let alpha = vtkhdf::read_cell_fields(file, &["volume_fraction"])
        .map_err(|e| read_error(file, e))?
        .remove(0);
    Ok((alpha.iter().zip(&geo.cell_centroid).zip(&geo.cell_volume))
        .filter(|((a, _), _)| **a > 1e-6)
        .map(|((a, x), v)| Piece {
            x: *x,
            volume: a * v,
            side: plan.file.pour.resolution,
        })
        .collect())
}

#[cfg(not(feature = "hdf5"))]
fn particles(_: &Plan, file: &Path) -> Result<Vec<Piece>> {
    Err(read_error(file, "this foehn is built without HDF5"))
}

#[cfg(not(feature = "hdf5"))]
fn liquid(_: &Plan, file: &Path, _: &mut Option<()>) -> Result<Vec<Piece>> {
    Err(read_error(file, "this foehn is built without HDF5"))
}

/// Measures the runs and writes `pour.json` and `pour.csv`.
fn report(plan: &Plan, out: &Path, solvers: &[Solver], ctx: &mut Ctx<'_>) -> Result<Report> {
    let mut runs = Vec::new();
    let mut csv = String::from(
        "solver,time,asked,poured,left,volume,area,radius,x_min,x_max,y_min,y_max,height,mean_height,load\n",
    );
    for s in solvers {
        let dir = out.join(s.name());
        let rows = rows(plan, *s, &dir)?;
        for r in &rows {
            let v = [
                r.time,
                r.asked,
                r.poured,
                r.left,
                r.volume,
                r.area,
                r.radius,
                r.lower[0],
                r.upper[0],
                r.lower[1],
                r.upper[1],
                r.height,
                r.mean_height,
                r.load,
            ];
            let v: Vec<String> = v.iter().map(|v| format!("{v:.6e}")).collect();
            // (writing to a string does not fail)
            let _ = writeln!(csv, "{},{}", s.name(), v.join(","));
        }
        if let Some(r) = rows.last() {
            ctx.line(&format!(
                "{:<9}  t = {} s: poured {:.4e} kg of {:.4e} kg, left {:.1e} kg; covers {:.4e} m2 (radius {:.2} mm), {:.2} mm at the thickest place, load {:.3e} N",
                s.name(), r.time, r.poured, r.asked, r.left, r.area, 1e3 * r.radius, 1e3 * r.height, r.load
            ));
        }
        runs.push(RunReport {
            solver: *s,
            dir,
            rows,
        });
    }
    let files = vec![out.join("pour.json"), out.join("pour.csv")];
    let report = Report {
        format: "foehncraft.pour-report",
        format_version: 1,
        pour: plan.name.clone(),
        runs,
        files,
    };
    std::fs::write(
        &report.files[0],
        serde_json::to_string_pretty(&report)? + "\n",
    )?;
    std::fs::write(&report.files[1], csv)?;
    Ok(report)
}

#[cfg(test)]
mod tests;
