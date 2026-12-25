//! `post.derive`: derived fields from a restart file (D72); `post.timing`:
//! where the wall time of a run goes.

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::diag;
use foehncraft_flow::engine;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

fn latest() -> PathBuf {
    PathBuf::from("latest")
}

/// Input of `post.derive`, the options of `foehn post derive`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DeriveInput {
    /// Flow case file (TOML) of the run.
    pub case: PathBuf,
    /// Restart file, or `latest` for the newest one of the output directory.
    #[serde(default = "latest")]
    pub restart: PathBuf,
    /// Derived fields (default: `output.derived` of the case, or every
    /// field the case allows when that is empty).
    #[serde(default)]
    pub fields: Option<Vec<String>>,
    /// File to write (default: `derived.vtkhdf` for `restart.h5`,
    /// `derived_<N>.vtkhdf` for `restart_<N>.h5`, next to the restart file).
    #[serde(default)]
    pub file: Option<PathBuf>,
    /// Case keys to override, `key=value` (D62).
    #[serde(default)]
    pub set: Vec<String>,
    /// Output directory of the run (overrides `output.directory`), where
    /// `latest` looks.
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// `post.derive`.
pub struct Derive;

impl Tool for Derive {
    const ID: &'static str = "post.derive";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Write the fields with derived fields (vorticity, Q, lambda2, wall shear stress, y+ ...) from a restart file of a case (D72).";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::WriteFiles;
    type Input = DeriveInput;
    type Output = serde_json::Value;

    /// The output directory of the run, where the fields are written.
    fn effects(a: &DeriveInput, ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        let case = engine::load(&a.case, &a.set, &ctx.roots)?;
        let (_, dir) = foehncraft_flow::case::output_dir(&case, &a.case, a.out.clone());
        let writes = match &a.file {
            Some(f) => vec![f.clone()],
            None => vec![dir],
        };
        Ok(crate::Effects {
            writes,
            ..Default::default()
        })
    }

    fn call(a: DeriveInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        use foehncraft_flow::case::output_dir;
        use foehncraft_flow::derived::{self, Derived};
        let roots = ctx.roots.clone();
        let case = engine::load(&a.case, &a.set, &roots)?;
        case.validate()?;
        let (_, dir) = output_dir(&case, &a.case, a.out.clone());
        let restart = if a.restart == Path::new("latest") {
            engine::latest_restart(&dir)?.ok_or_else(|| {
                diag::err(diag::Diagnostic::new(
                    diag::RUN_NO_RESTART,
                    format!(
                        "--restart latest: no restart file (restart.h5, restart_<N>.h5) in {}",
                        dir.display()
                    ),
                ))
            })?
        } else {
            a.restart.clone()
        };
        roots.check_read(&restart, "the restart file")?;
        let list: Vec<Derived> = match &a.fields {
            Some(names) => names
                .iter()
                .map(|n| {
                    Derived::parse(n.trim()).ok_or_else(|| {
                        let all: Vec<&str> = Derived::ALL.iter().map(|d| d.name()).collect();
                        diag::err(diag::Diagnostic::new(
                            diag::CASE_BAD_VALUE,
                            format!("unknown derived field `{n}`; known: {}", all.join(", ")),
                        ))
                    })
                })
                .collect::<Result<_>>()?,
            None if !case.output.derived.is_empty() => case.output.derived.clone(),
            // every field the case allows: the pressure coefficient only
            // with a reference, the turbulence fields with a model, the
            // wall heat values with the energy equation
            None => Derived::ALL
                .into_iter()
                .filter(|d| derived::validate_list(&case, &[*d]).is_ok())
                .collect(),
        };
        let file = a.file.clone().unwrap_or_else(|| {
            let stem = restart
                .file_stem()
                .map_or("restart".into(), |s| s.to_string_lossy().into_owned());
            let name = match stem.strip_prefix("restart") {
                Some(rest) => format!("derived{rest}.vtkhdf"),
                None => format!("{stem}_derived.vtkhdf"),
            };
            restart.with_file_name(name)
        });
        if let Some(d) = file.parent().filter(|d| !d.as_os_str().is_empty()) {
            roots.check_write(d)?;
        }
        let rep = derived::from_restart(&case, &restart, &list, &file)?;
        let at = match (rep.step, rep.time) {
            (Some(n), Some(t)) => format!("step {n}, t = {t} s"),
            _ => format!("iteration {}", rep.iteration),
        };
        ctx.line(&format!(
            "{}: {} cells at {at} from {}",
            rep.file.display(),
            rep.cells,
            rep.restart.display()
        ));
        ctx.line(&format!(
            "  derived: {}",
            rep.derived
                .iter()
                .map(|d| d.name())
                .collect::<Vec<_>>()
                .join(", ")
        ));
        Ok(serde_json::to_value(&rep)?)
    }
}

/// 0, 1, 2 of `x`, `y`, `z`.
fn direction(key: &str, name: &str) -> Result<usize> {
    (["x", "y", "z"].iter().position(|d| *d == name)).ok_or_else(|| {
        diag::err(diag::Diagnostic::new(
            diag::CASE_BAD_VALUE,
            format!("{key}: unknown direction `{name}`; known: x, y, z"),
        ))
    })
}

/// The periodic directions of a list of names.
fn directions(names: &[String]) -> Result<[bool; 3]> {
    let mut periodic = [false; 3];
    for p in names {
        periodic[direction("periodic", p)?] = true;
    }
    Ok(periodic)
}

/// Input of `post.apriori`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AprioriInput {
    /// Fields file of a run with two fluids on a fine mesh of equal
    /// hexahedra (its `fields*.vtkhdf`).
    pub source: PathBuf,
    /// Filter widths in cells of that mesh (default 2, 4 and 8, as far as
    /// they divide it into at least 3 blocks each way).
    #[serde(default)]
    pub widths: Vec<usize>,
    /// Periodic directions: `x`, `y`, `z`.
    #[serde(default)]
    pub periodic: Vec<String>,
    /// Kinematic viscosities of phase 1 and phase 2 (m²/s), for C_ε.
    #[serde(default)]
    pub viscosity: Option<[f64; 2]>,
    /// Smoothing passes of the curvature on the coarse mesh (`[vof]
    /// smoothing`, default 2).
    #[serde(default)]
    pub smoothing: Option<usize>,
    /// The same on the fine mesh (default 4).
    #[serde(default)]
    pub smoothing_fine: Option<usize>,
}

/// `post.apriori`.
pub struct Apriori;

impl Tool for Apriori {
    const ID: &'static str = "post.apriori";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Test the subgrid models of a large-eddy simulation of two fluids (D490) on a run with a fine mesh: filter its fields over blocks of cells and compare the exact subgrid flux of the volume fraction, surface tension and kinetic energy with the models: correlation and best coefficient.";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = AprioriInput;
    type Output = foehncraft_flow::apriori::Report;

    fn call(a: AprioriInput, ctx: &mut Ctx<'_>) -> Result<foehncraft_flow::apriori::Report> {
        ctx.roots.check_read(&a.source, "the fields file")?;
        let periodic = directions(&a.periodic)?;
        let r = foehncraft_flow::apriori::run(
            &a.source,
            &foehncraft_flow::apriori::Options {
                widths: a.widths.clone(),
                periodic,
                viscosity: a.viscosity,
                smoothing: a.smoothing.unwrap_or(2),
                smoothing_fine: a.smoothing_fine.unwrap_or(4),
            },
        )?;
        ctx.line(&format!(
            "{}: {} x {} x {} cells",
            r.source.display(),
            r.cells[0],
            r.cells[1],
            r.cells[2]
        ));
        ctx.line(
            "  correlation with the exact term over the interface cells, and the coefficient \
             of the best fit (1: the model needs none)",
        );
        let row = |name: &str, a: &foehncraft_flow::apriori::Agreement| {
            format!(
                "    {name:<44} {:>6.2}   along the normal {:>6.2}   coefficient {:>7.3}",
                a.correlation, a.correlation_normal, a.coefficient
            )
        };
        for w in &r.widths {
            ctx.line(&format!(
                "  filter {} cells ({:.3e} m): {} interface cells, {:.1} cells per drop diameter",
                w.cells_across, w.delta, w.interface_cells, w.cells_per_drop_diameter
            ));
            let (f, t) = (&w.volume_fraction_flux, &w.surface_tension);
            ctx.line(&row(
                "volume fraction flux, scale similarity",
                &f.scale_similarity,
            ));
            ctx.line(&row("volume fraction flux, bimodal", &f.bimodal));
            ctx.line(&row(
                "volume fraction flux, gradient diffusion",
                &f.gradient_diffusion,
            ));
            ctx.line(&row(
                "surface tension, scale similarity",
                &t.scale_similarity,
            ));
            ctx.line(&row("power of the surface tension", &t.power));
            for (name, e) in [
                ("interface", &w.energy_interface),
                ("one fluid", &w.energy_bulk),
            ] {
                ctx.line(&format!(
                    "    k equation, {name}: C_k {:.3}{}, stress correlation {:.2}",
                    e.c_k,
                    e.c_epsilon
                        .map_or(String::new(), |c| format!(", C_epsilon {c:.2}")),
                    e.stress_correlation
                ));
            }
        }
        Ok(r)
    }
}

/// Input of `post.aposteriori`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AposterioriInput {
    /// Output folder of the run on the fine mesh (with `series.json`).
    pub reference: PathBuf,
    /// The runs on coarse meshes, whose cells are blocks of n x n x n cells
    /// of the fine one.
    pub runs: Vec<foehncraft_flow::aposteriori::Named>,
    /// Densities of phase 1 and phase 2 (kg/m³).
    pub density: [f64; 2],
    /// Periodic directions: `x`, `y`, `z`; the spectra go along them.
    #[serde(default)]
    pub periodic: Vec<String>,
    /// The direction across the mixed layer (default `z`).
    #[serde(default)]
    pub axis: Option<String>,
    /// Only the times nearest to these (s; default every time that the
    /// fine run and a coarse one have written).
    #[serde(default)]
    pub times: Vec<f64>,
}

/// `post.aposteriori`.
pub struct Aposteriori;

impl Tool for Aposteriori {
    const ID: &'static str = "post.aposteriori";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Compare large-eddy simulations of two fluids on coarse meshes with a run on a fine one (D490, LM5): filter the fine fields to the mesh of each run and compare kinetic energy, spectra, interface area, mixed layer, drop sizes and the volume fraction itself at every common time.";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = AposterioriInput;
    type Output = foehncraft_flow::aposteriori::Report;

    fn call(
        a: AposterioriInput,
        ctx: &mut Ctx<'_>,
    ) -> Result<foehncraft_flow::aposteriori::Report> {
        ctx.roots.check_read(&a.reference, "the fine run")?;
        for r in &a.runs {
            ctx.roots.check_read(&r.directory, "a coarse run")?;
        }
        let r = foehncraft_flow::aposteriori::run(
            &a.reference,
            &a.runs,
            &foehncraft_flow::aposteriori::Options {
                periodic: directions(&a.periodic)?,
                density: a.density,
                axis: match &a.axis {
                    Some(d) => direction("axis", d)?,
                    None => 2,
                },
                times: a.times.clone(),
            },
        )?;
        ctx.line(&format!(
            "{}: {} x {} x {} cells, filtered to the mesh of each run; run over fine, 1 is perfect",
            r.reference.display(),
            r.cells[0],
            r.cells[1],
            r.cells[2]
        ));
        for c in &r.runs {
            ctx.line(&format!(
                "  {}: {} x {} x {} cells, mesh ratio {}",
                c.name, c.cells[0], c.cells[1], c.cells[2], c.mesh_ratio
            ));
            ctx.line(
                "    time s   energy  small scales  interface  layer  profile rms  correlation  drops 1  (fine)  drops 2  (fine)",
            );
            for m in &c.moments {
                ctx.line(&format!(
                    "    {:<7.4} {:>7.3} {:>13} {:>10.3} {:>6.3} {:>12.4} {:>12.3} {:>8} {:>7} {:>8} {:>7}",
                    m.time,
                    m.kinetic_energy_ratio,
                    m.small_scales_ratio
                        .map_or("-".into(), |s| format!("{s:.3}")),
                    m.interface_area_ratio,
                    m.layer_thickness_ratio,
                    m.profile_error,
                    m.field_correlation,
                    m.run.drops_1.number,
                    m.fine.drops_1.number,
                    m.run.drops_2.number,
                    m.fine.drops_2.number,
                ));
            }
        }
        Ok(r)
    }
}

/// Input of `post.dataset`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DatasetInput {
    /// Fields file of a run (VTKHDF): its `fields*.vtkhdf`, or the
    /// `derived*.vtkhdf` of `post.derive` with the invariant features
    /// (D166) and other derived fields.
    pub source: PathBuf,
    /// Dataset file to write (HDF5; default `dataset.h5` beside `source`).
    #[serde(default)]
    pub file: Option<PathBuf>,
    /// Cell fields to write (default all); a vector by its stem
    /// (`velocity` for `velocity_x`, `_y`, `_z`).
    #[serde(default)]
    pub fields: Vec<String>,
    /// Fidelity of the run, the mesh level (D67), written as an attribute.
    #[serde(default)]
    pub fidelity: Option<u32>,
}

fn dataset_file(a: &DatasetInput) -> PathBuf {
    a.file
        .clone()
        .unwrap_or_else(|| a.source.with_file_name("dataset.h5"))
}

/// `post.dataset`.
pub struct Dataset;

impl Tool for Dataset {
    const ID: &'static str = "post.dataset";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Write a run as a learning sample (D106): cell centres and volumes, the cell fields, the face graph and the boundary faces with the provenance of the run, one HDF5 file in the format foehncraft.dataset.";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::WriteFiles;
    type Input = DatasetInput;
    type Output = foehncraft_flow::dataset::Exported;

    /// The dataset file.
    fn effects(a: &DatasetInput, _ctx: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: vec![dataset_file(a)],
            ..Default::default()
        })
    }

    fn call(a: DatasetInput, ctx: &mut Ctx<'_>) -> Result<foehncraft_flow::dataset::Exported> {
        let roots = ctx.roots.clone();
        roots.check_read(&a.source, "the fields file")?;
        let file = dataset_file(&a);
        if let Some(d) = file.parent().filter(|d| !d.as_os_str().is_empty()) {
            roots.check_write(d)?;
        }
        let r = foehncraft_flow::dataset::export(&a.source, &file, &a.fields, a.fidelity)?;
        ctx.line(&format!(
            "{}: {} cells, {} interior faces, {} boundary faces; fields {}",
            r.file.display(),
            r.cells,
            r.interior_faces,
            r.boundary_faces,
            r.fields
                .iter()
                .map(|(n, w)| if *w == 1 {
                    n.clone()
                } else {
                    format!("{n} ({w})")
                })
                .collect::<Vec<_>>()
                .join(", ")
        ));
        Ok(r)
    }
}

/// Input of `post.datums`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DatumReportInput {
    /// Flow case file (TOML) with the `[[datum]]` tables.
    pub case: PathBuf,
    /// Restart file, or `latest` for the newest one of the output directory.
    #[serde(default = "latest")]
    pub restart: PathBuf,
    /// Only these datums (default: all of the case).
    #[serde(default)]
    pub datums: Vec<String>,
    /// Case keys to override, `key=value` (D62); datums can be added this
    /// way only in the case file.
    #[serde(default)]
    pub set: Vec<String>,
    /// Output directory of the run (overrides `output.directory`), where
    /// `latest` looks.
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// `post.datums`.
pub struct DatumReport;

impl Tool for DatumReport {
    const ID: &'static str = "post.datums";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Gas flow through the datums of a case (mass, volume and momentum flow, area and mass-flow averages, cut error) from a restart file, without a rerun (D262, D267).";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = DatumReportInput;
    type Output = serde_json::Value;

    fn call(a: DatumReportInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let roots = ctx.roots.clone();
        let case = engine::load(&a.case, &a.set, &roots)?;
        case.validate()?;
        let restart = restart_of(&case, &a.case, &a.restart, a.out.clone())?;
        roots.check_read(&restart, "the restart file")?;
        let rep = foehncraft_flow::derived::datum_report(&case, &restart, &a.datums)?;
        for d in &rep.datums {
            ctx.line(&format!(
                "{} ({}{}):",
                d.name,
                d.kind,
                if d.exact { ", exact" } else { "" }
            ));
            for (k, v) in &d.values {
                ctx.line(&format!("  {k:<24} {v:.6e}"));
            }
        }
        Ok(serde_json::to_value(&rep)?)
    }
}

fn restart_of(
    case: &foehncraft_flow::case::FlowCase,
    file: &Path,
    restart: &Path,
    out: Option<PathBuf>,
) -> Result<PathBuf> {
    let (_, dir) = foehncraft_flow::case::output_dir(case, file, out);
    if restart == Path::new("latest") {
        engine::latest_restart(&dir)?.ok_or_else(|| {
            diag::err(diag::Diagnostic::new(
                diag::RUN_NO_RESTART,
                format!(
                    "--restart latest: no restart file (restart.h5, restart_<N>.h5) in {}",
                    dir.display()
                ),
            ))
        })
    } else {
        Ok(restart.to_path_buf())
    }
}

/// Input of `post.droplets` and `post.penetration`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SprayFileInput {
    /// Flow case file (TOML) of the run: the liquid, the injectors and the
    /// penetration settings.
    pub case: PathBuf,
    /// Parcel file (`spray/parcels_<step>.vtkhdf`).
    pub file: PathBuf,
    /// Histogram bins (default 40).
    #[serde(default)]
    pub bins: Option<usize>,
    /// Smallest diameter of the histogram (m, default 1e-6).
    #[serde(default)]
    pub min: Option<f64>,
    /// Largest diameter of the histogram (m, default 1e-3).
    #[serde(default)]
    pub max: Option<f64>,
    /// Linear bins instead of logarithmic ones.
    #[serde(default)]
    pub linear: bool,
    /// Only the parcels inside this box or cylinder datum of the case.
    #[serde(default)]
    pub datum: Option<String>,
    /// Case keys to override, `key=value` (D62).
    #[serde(default)]
    pub set: Vec<String>,
}

fn spray_file(
    a: &SprayFileInput,
    ctx: &mut Ctx<'_>,
) -> Result<foehncraft_flow::spray::FileStatistics> {
    let roots = ctx.roots.clone();
    let case = engine::load(&a.case, &a.set, &roots)?;
    roots.check_read(&a.file, "the parcel file")?;
    let mut spec = foehncraft_flow::spray::HistSpec::default();
    if let Some(b) = a.bins {
        spec.bins = b;
    }
    if let Some(x) = a.min {
        spec.min = x;
    }
    if let Some(x) = a.max {
        spec.max = x;
    }
    spec.log = !a.linear;
    anyhow::ensure!(
        spec.bins > 0 && spec.max > spec.min && (!spec.log || spec.min > 0.0),
        "histogram: bins > 0 and 0 < min < max"
    );
    foehncraft_flow::spray::file_statistics(&case, &a.file, spec, a.datum.as_deref())
}

/// `post.droplets`.
pub struct SprayStatistics;

impl Tool for SprayStatistics {
    const ID: &'static str = "post.droplets";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Droplet statistics of a parcel file: D10, D20, D30, D32, D43, Dv10, Dv50, Dv90, span, velocities, histogram and Rosin-Rammler fit, from the same moment sums as the run (D264, D267).";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = SprayFileInput;
    type Output = serde_json::Value;

    fn call(a: SprayFileInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let r = spray_file(&a, ctx)?;
        let s = &r.statistics;
        ctx.line(&format!(
            "{}: {} parcels, {:.4e} droplets, {:.4e} kg",
            r.file.display(),
            s.parcels,
            s.droplets,
            s.mass
        ));
        ctx.line(&format!(
            "  D10 {:.4e}  D32 {:.4e}  D43 {:.4e}  Dv10 {:.4e}  Dv50 {:.4e}  Dv90 {:.4e} m  span {:.3}",
            s.d10, s.d32, s.d43, s.dv10, s.dv50, s.dv90, s.span
        ));
        Ok(serde_json::to_value(&r)?)
    }
}

/// `post.penetration`.
pub struct SprayPenetration;

impl Tool for SprayPenetration {
    const ID: &'static str = "post.penetration";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Liquid penetration per injector of a parcel file: the distance within which the share `penetration_fraction` of the liquid lies, and the farthest parcel (D265, D267).";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = SprayFileInput;
    type Output = serde_json::Value;

    fn call(a: SprayFileInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let r = spray_file(&a, ctx)?;
        for i in &r.injectors {
            ctx.line(&format!(
                "{}: {} parcels, {:.4e} kg, penetration {:.4e} m, farthest {:.4e} m",
                i.name, i.parcels, i.mass, i.penetration, i.farthest
            ));
        }
        Ok(serde_json::json!({
            "file": r.file,
            "time": r.time,
            "step": r.step,
            "injectors": r.injectors,
            "definitions": r.definitions,
        }))
    }
}

/// Input of `post.timing`, the argument of `foehn post timing`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TimingInput {
    /// Output directory of a running, stopped or finished flow run.
    pub directory: PathBuf,
}

/// `post.timing`.
pub struct Timing;

impl Tool for Timing {
    const ID: &'static str = "post.timing";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Where the wall time of a flow run goes, also while it runs: seconds per phase, busy cores, slow iterations, and the settings that help.";
    const CATEGORY: Category = Category::Post;
    const ACTION: Action = Action::Read;
    type Input = TimingInput;
    type Output = foehncraft_flow::run_timing::Analysis;

    fn call(a: TimingInput, ctx: &mut Ctx<'_>) -> Result<Self::Output> {
        ctx.roots
            .check_read(&a.directory, "the output directory of the run")?;
        let t = foehncraft_flow::run_timing::read(&a.directory)?;
        ctx.line(&format!(
            "{} {}s up to {} {} in {:.1} s, median {:.2} s, {} cells",
            t.count, t.unit, t.unit, t.at, t.wall, t.median, t.cells
        ));
        for p in &t.phases {
            ctx.line(&format!(
                "  {:<18} {:>10.1} s {:>5.1} %",
                p.phase,
                p.seconds,
                100.0 * p.share
            ));
        }
        if let (Some(c), Some(n)) = (t.cores_busy, t.threads) {
            ctx.line(&format!("  busy cores {c:.1} of {n} threads"));
        }
        if t.slow > 0 {
            ctx.line(&format!(
                "  {} slow {}s cost {:.1} s more than the median",
                t.slow, t.unit, t.slow_seconds
            ));
        }
        for l in t.lines() {
            ctx.line(&l);
        }
        if t.findings.is_empty() {
            ctx.line("no finding: nothing stands out");
        }
        Ok(t)
    }
}
