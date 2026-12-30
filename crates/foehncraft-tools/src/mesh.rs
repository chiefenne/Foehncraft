//! `mesh.process`: build or read a mesh, check, partition and write it.

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_mesh::surface::file::{self, Source};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Input of `mesh.process`, the options of `foehn mesh`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MeshInput {
    /// Mesh case file (TOML) or a mesh file (Gmsh or Fluent `.msh`, SU2,
    /// CGNS, VTK, an OpenFOAM case or polyMesh directory).
    pub input: PathBuf,
    /// Number of parts (overrides `partition.parts`).
    #[serde(default)]
    pub parts: Option<usize>,
    /// Partitioning method: `metis` or `rcb` (overrides `partition.method`).
    #[serde(default)]
    pub method: Option<String>,
    /// Cell order: `none`, `rcm` or `shuffle` (overrides `mesh.renumber`).
    #[serde(default)]
    pub renumber: Option<String>,
    /// Random points of the point-location test (overrides
    /// `check.locate_points`).
    #[serde(default)]
    pub locate: Option<usize>,
    /// Do not write the VTKHDF file.
    #[serde(default)]
    pub no_vtkhdf: bool,
    /// Also write the mesh as `mesh.vtu`.
    #[serde(default)]
    pub vtu: bool,
    /// Output directory (overrides `output.directory`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// Output of `mesh.process`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct MeshOutput {
    /// Every check of the quality report passed.
    pub valid: bool,
    /// The files written.
    pub files: Vec<PathBuf>,
}

fn bad(msg: &str) -> anyhow::Error {
    anyhow::anyhow!("{msg}")
}

/// `mesh.process`.
pub struct Process;

impl Tool for Process {
    const ID: &'static str = "mesh.process";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Build or read a mesh, check it, partition it and write the quality report and a VTKHDF file.";
    const CATEGORY: Category = Category::Mesh;
    const ACTION: Action = Action::WriteFiles;
    type Input = MeshInput;
    type Output = MeshOutput;

    /// The output directory, when the input names one.
    fn effects(a: &MeshInput, _: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: a.out.iter().cloned().collect(),
            ..Default::default()
        })
    }

    fn call(a: MeshInput, ctx: &mut Ctx<'_>) -> Result<MeshOutput> {
        use foehncraft_mesh::case::MeshCase;
        ctx.roots.check_read(&a.input, "the mesh input")?;
        let mut case = if foehncraft_mesh::format::is_mesh_file(&a.input) {
            MeshCase::for_file(&a.input)
        } else {
            MeshCase::from_file(&a.input).map_err(foehncraft_flow::diag::case_error)?
        };
        if let Some(r) = &case.mesh.refine {
            ctx.roots
                .check_read(&r.result, "the result that steers the refinement")?;
        }
        let name = a
            .input
            .file_stem()
            .map_or("mesh".into(), |s| s.to_string_lossy().into_owned());
        if let Some(p) = a.parts {
            case.partition.parts = p;
        }
        if let Some(m) = &a.method {
            case.partition.method = match m.as_str() {
                "metis" => foehncraft_mesh::partition::Method::Metis,
                "rcb" => foehncraft_mesh::partition::Method::Rcb,
                _ => return Err(bad("--method: metis or rcb")),
            };
        }
        if let Some(r) = &a.renumber {
            use foehncraft_mesh::renumber::Ordering;
            case.mesh.renumber = match r.as_str() {
                "none" => Ordering::None,
                "rcm" => Ordering::Rcm,
                "shuffle" => Ordering::Shuffle,
                _ => return Err(bad("--renumber: none, rcm or shuffle")),
            };
        }
        if let Some(n) = a.locate {
            case.check.locate_points = n;
        }
        if a.no_vtkhdf {
            case.output.vtkhdf = false;
        }
        if a.vtu {
            case.output.vtu = true;
        }
        if a.out.is_some() {
            case.output.directory = a.out.clone();
        }
        if let Some(d) = &case.output.directory {
            ctx.roots.check_write(d)?;
        }
        let (report, files) = foehncraft_mesh::case::run(&case, &name, &mut |l| ctx.line(l))?;
        for f in &files {
            ctx.line(&format!("wrote {}", f.display()));
        }
        Ok(MeshOutput {
            valid: report.quality.ok(),
            files,
        })
    }

    fn exit_code(o: &MeshOutput) -> i32 {
        if o.valid { 0 } else { 2 }
    }
}

/// Input of `mesh.surface`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SurfaceInput {
    /// The surface: STL (ASCII or binary), a surface file of MurmelCraft or
    /// STEP, told apart by the content.
    pub input: PathBuf,
    /// Factor from the file's length unit to metres (default 1e-3, a file in
    /// millimetres; STEP states its unit, the factor comes on top, default
    /// 1).
    #[serde(default)]
    pub scale: Option<f64>,
    /// How finely the faces of a STEP file are cut into triangles, as in
    /// `[[immersed.body]] resolution`.
    #[serde(default)]
    pub resolution: file::Resolution,
}

/// One item of the list of what is wrong with a surface: the same list,
/// codes and repairs as KoflCraft's `kofl heal` and MurmelCraft's Heal
/// step.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SurfaceItem {
    /// Its number, for `items` of `mesh.heal`.
    pub number: u32,
    /// Its code (`HEAL01` to `HEAL13`).
    pub code: &'static str,
    /// Its kind (`hole`, `winding`, `self_intersection`, …).
    pub kind: String,
    /// What it is, in words.
    pub what: String,
    /// A point on it, in the unit of the file.
    pub at: [f64; 3],
    /// Its box, in the unit of the file.
    pub bounds: [[f64; 3]; 2],
    /// Triangles it has.
    pub triangles: usize,
    /// It keeps the surface from being a solid.
    pub breaks_solid: bool,
    /// The repair `mesh.heal` does by default.
    pub repair: serde_json::Value,
    /// The repairs to choose from, the default first.
    pub choices: Vec<serde_json::Value>,
}

/// Items listed at most.
const LISTED: usize = 200;

fn listed(
    report: &foehncraft_mesh::surface::heal::HealReport,
) -> Result<(Vec<SurfaceItem>, usize)> {
    use foehncraft_mesh::surface::heal;
    let all = heal::items(report);
    let left = all.len().saturating_sub(LISTED);
    let items = (all.into_iter().take(LISTED))
        .map(|i| {
            Ok(SurfaceItem {
                number: i.number,
                code: i.code(),
                kind: heal::kind_name(i.kind),
                what: heal::words(i),
                at: i.at,
                bounds: i.bounds,
                triangles: i.triangles.len(),
                breaks_solid: i.stops_mesh,
                repair: serde_json::to_value(i.default_option)?,
                choices: (i.choices().into_iter())
                    .map(serde_json::to_value)
                    .collect::<Result<_, _>>()?,
            })
        })
        .collect::<Result<_>>()?;
    Ok((items, left))
}

/// Output of `mesh.surface`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SurfaceOutput {
    /// What the file is: `STL`, `surface file` or `STEP`.
    pub file: String,
    /// The factor from its coordinates to metres (STEP: on its metres).
    pub scale: f64,
    /// The patch names of the file, for `patches = "solids"` of a body
    /// (empty for a binary STL).
    pub patches: Vec<String>,
    /// Closed, outward, no self-intersections, no degenerate or duplicate
    /// triangles: usable as a solid body as it is.
    pub clean: bool,
    /// The report (counts, first defects, findings IMM001 to IMM009).
    pub report: foehncraft_mesh::surface::SurfaceReport,
    /// What `mesh.heal` can repair, the items that break the solid first
    /// (at most 200), in the unit of the file (STEP: in metres).
    pub items: Vec<SurfaceItem>,
    /// Items beyond those listed.
    pub items_not_listed: usize,
}

/// `mesh.surface`: the surface check of L13 stage 0 (D225).
pub struct SurfaceCheck;

impl Tool for SurfaceCheck {
    const ID: &'static str = "mesh.surface";
    const VERSION: u32 = 2;
    const SUMMARY: &'static str = "Check a surface (STL, surface file of MurmelCraft or STEP) before it becomes an immersed body: closed, orientation, holes, non-manifold edges, self-intersections, degenerate and duplicate triangles, cavities wound the wrong way, units (exact predicates, nothing changed). Lists what `mesh.heal` can repair.";
    const CATEGORY: Category = Category::Mesh;
    const ACTION: Action = Action::Read;
    type Input = SurfaceInput;
    type Output = SurfaceOutput;

    fn call(a: SurfaceInput, ctx: &mut Ctx<'_>) -> Result<SurfaceOutput> {
        ctx.roots.check_read(&a.input, "the surface")?;
        let file = file::read(&a.input, a.scale, a.resolution).map_err(|e| bad(&e))?;
        ctx.line(&file.words());
        let (kind, scale) = (file.source, file.scale);
        let stl = &file.tagged;
        let report = checked(stl, scale);
        let (items, items_not_listed) = listed(
            &foehncraft_mesh::surface::heal::Broken::new(stl)
                .map_err(|e| bad(&e))?
                .check(&Default::default())?,
        )?;
        ctx.line(&format!(
            "{} triangles, {} corners, {} pieces, area {:.6e} m², volume {:.6e} m³, {}",
            report.triangles,
            report.vertices,
            report.components,
            report.area,
            report.volume,
            if report.closed { "closed" } else { "open" }
        ));
        for f in &report.findings {
            ctx.line(&format!("{} {}", f.code, f.message));
        }
        if !report.clean() && !items.is_empty() {
            ctx.line(match kind {
                Source::Stl => "`mesh.heal` repairs a copy: see `items`",
                Source::SurfaceFile => "MurmelCraft's Heal step repairs it: see `items`",
                Source::Step => "the CAD program repairs it: see `items`",
            });
        }
        Ok(SurfaceOutput {
            file: file.source.words().into(),
            scale,
            patches: file.tagged.solids.clone(),
            clean: report.clean(),
            report,
            items,
            items_not_listed,
        })
    }

    fn exit_code(o: &SurfaceOutput) -> i32 {
        if o.report.findings.iter().any(|f| f.code == "IMM001") {
            2
        } else {
            0
        }
    }
}

/// The surface check of the triangles of a file, scaled to metres.
fn checked(
    stl: &foehncraft_mesh::format::stl::Tagged,
    scale: f64,
) -> foehncraft_mesh::surface::SurfaceReport {
    let tris: Vec<_> = (stl.triangles.iter())
        .map(|t| t.map(|p| p.map(|x| x * scale)))
        .collect();
    foehncraft_mesh::surface::check(&foehncraft_mesh::surface::Surface::new(&tris))
}

/// Input of `mesh.heal`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HealInput {
    /// Triangle surface (STL, ASCII or binary, or a surface file of
    /// MurmelCraft). It is never changed.
    pub input: PathBuf,
    /// The new file (ASCII STL, a solid per patch, with the numbers of the
    /// input; a surface file that states another unit is written in
    /// millimetres).
    pub output: PathBuf,
    /// Every default repair: also fins and small loose pieces removed,
    /// holes filled, crossings cut. Without it, and without `items`, only
    /// the repairs that keep the shape: near points joined, duplicates and
    /// triangles without area out, every shell wound the right way.
    #[serde(default)]
    pub all: bool,
    /// Repair only these items of `mesh.surface` (all of one kind).
    #[serde(default)]
    pub items: Vec<u32>,
    /// The repair of `items`, one of their `choices` (default: the first).
    #[serde(default)]
    pub repair: Option<serde_json::Value>,
    /// The cell size of the mesh around the body, which says what is small,
    /// in the unit of the file (default: the box diagonal over 50).
    /// `mesh.surface` numbers its items with the default.
    #[serde(default)]
    pub cell_size: Option<f64>,
    /// Points closer than this are one point, in the unit of the file
    /// (default: a millionth of the box diagonal).
    #[serde(default)]
    pub weld_tol: Option<f64>,
}

/// One repair of `mesh.heal`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct HealStep {
    /// The repair.
    pub repair: serde_json::Value,
    /// What was done, in words.
    pub what: String,
    /// Points before and after.
    pub points: [usize; 2],
    /// Triangles before and after.
    pub triangles: [usize; 2],
}

/// Output of `mesh.heal`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct HealOutput {
    /// The new file, read back, is a clean solid (`clean` of
    /// `mesh.surface`).
    pub clean: bool,
    /// The file written.
    pub file: PathBuf,
    /// The repairs, in order.
    pub repairs: Vec<HealStep>,
    /// Its solids, in file order: those of the input, then an `opening` per
    /// hole closed flat.
    pub solids: Vec<String>,
    /// The report of `mesh.surface` on the new file, in the unit of the
    /// file.
    pub report: foehncraft_mesh::surface::SurfaceReport,
    /// What is still in the list of `mesh.surface`.
    pub items: Vec<SurfaceItem>,
    /// Items beyond those listed.
    pub items_not_listed: usize,
}

/// `mesh.heal`: repairs of a surface, on request, into a new file (owner
/// decision of 2026-12-26).
pub struct Heal;

impl Tool for Heal {
    const ID: &'static str = "mesh.heal";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Repair a triangle surface (STL or surface file of MurmelCraft) into a new file: join near points, remove duplicates, wind every shell the right way; with `all` also remove fins and small loose pieces, fill holes and cut crossings; or one repair on chosen items of `mesh.surface`. The input stays as it is.";
    const CATEGORY: Category = Category::Mesh;
    const ACTION: Action = Action::WriteFiles;
    type Input = HealInput;
    type Output = HealOutput;

    fn effects(a: &HealInput, _: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: vec![a.output.clone()],
            ..Default::default()
        })
    }

    fn call(a: HealInput, ctx: &mut Ctx<'_>) -> Result<HealOutput> {
        use foehncraft_mesh::{format::stl, surface::heal};
        ctx.roots.check_read(&a.input, "the surface")?;
        ctx.roots.check_write(&a.output)?;
        for (what, v) in [("cell_size", a.cell_size), ("weld_tol", a.weld_tol)] {
            if v.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
                return Err(bad(&format!("{what}: a positive number")));
            }
        }
        if a.all && !a.items.is_empty() {
            return Err(bad("give `all` or `items`, not both"));
        }
        if a.repair.is_some() && a.items.is_empty() {
            return Err(bad("`repair` needs the `items` it is for"));
        }
        let same = |x: &PathBuf| std::fs::canonicalize(x).ok();
        if same(&a.output).is_some_and(|o| Some(o) == same(&a.input)) {
            return Err(bad("`output` is the input: the repair goes to a new file"));
        }
        let repair = (a.repair.clone().map(serde_json::from_value::<heal::Repair>))
            .transpose()
            .map_err(|e| bad(&format!("repair: {e}; take one of the item's `choices`")))?;
        let sizes = heal::Sizes {
            cell_size: a.cell_size,
            weld_tol: a.weld_tol,
        };
        // in the unit of the file
        let input = file::read(&a.input, None, Default::default()).map_err(|e| bad(&e))?;
        if input.source == Source::Step {
            return Err(bad(
                "a STEP file holds exact faces: repair it in the CAD program, or save it as an STL",
            ));
        }
        // an STL states no unit and is read as millimetres: a surface file
        // in another one is written in millimetres
        let to_mm = if input.scale == 1e-3 {
            1.0
        } else {
            input.scale / 1e-3
        };
        let input = input.tagged;
        let mut b = heal::Broken::new(&input).map_err(|e| bad(&e))?;
        if !a.items.is_empty() {
            b.apply(&a.items, repair, &sizes)?;
        } else if a.all {
            b.all(&sizes)?;
        } else {
            b.safe(&sizes)?;
        }
        let repairs = (b.log().iter())
            .map(|e| {
                Ok(HealStep {
                    repair: serde_json::to_value(e.repair)?,
                    what: e.words(),
                    points: e.points,
                    triangles: e.triangles,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        for r in &repairs {
            ctx.line(&r.what);
        }
        if repairs.is_empty() {
            ctx.line("nothing to repair this way");
        }
        let mut healed = b.surface();
        if to_mm != 1.0 {
            for x in healed.triangles.iter_mut().flatten().flatten() {
                *x *= to_mm;
            }
            ctx.line(&format!(
                "the STL is in millimetres: {to_mm} times the numbers of the file"
            ));
        }
        let sizes = heal::Sizes {
            cell_size: a.cell_size.map(|x| x * to_mm),
            weld_tol: a.weld_tol.map(|x| x * to_mm),
        };
        std::fs::write(&a.output, heal::to_stl(&healed))
            .map_err(|e| bad(&format!("{}: {e}", a.output.display())))?;
        // judged on the file as it is read
        let written = stl::read_tagged(&a.output).map_err(|e| bad(&e))?;
        let report = checked(&written, 1.0);
        let left = heal::Broken::new(&written)
            .map_err(|e| bad(&e))?
            .check(&sizes)?;
        let (items, items_not_listed) = listed(&left)?;
        for f in report.findings.iter().filter(|f| f.code != "IMM009") {
            ctx.line(&format!("{} {}", f.code, f.message));
        }
        ctx.line(&format!(
            "wrote {}: {} triangles, {}",
            a.output.display(),
            report.triangles,
            if report.clean() {
                "a clean solid"
            } else {
                "not a clean solid yet"
            }
        ));
        Ok(HealOutput {
            clean: report.clean(),
            file: a.output,
            repairs,
            solids: written.solids,
            report,
            items,
            items_not_listed,
        })
    }

    fn exit_code(o: &HealOutput) -> i32 {
        if o.clean { 0 } else { 2 }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use foehncraft_flow::engine::BuildInfo;
    use std::path::Path;

    /// An STL says no unit and is read as millimetres, so the repaired STL
    /// of a surface file in metres (made from a STEP file) must hold
    /// millimetres: the 10 mm sphere stays 10 mm. An STL keeps its numbers.
    #[test]
    fn heal_writes_a_surface_file_in_metres_as_millimetres() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../foehncraft-mesh/tests/data/surface/sphere_of_step.vtkhdf");
        let dir = std::env::temp_dir().join(format!("foehn-heal-unit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let heal = |input: PathBuf, output: &str| {
            let input: HealInput = serde_json::from_value(serde_json::json!({
                "input": input,
                "output": dir.join(output),
            }))
            .unwrap();
            let mut ctx = Ctx::new(BuildInfo::default());
            Heal::call(input, &mut ctx).unwrap()
        };
        let size = |path: &Path| {
            let s = file::read(path, None, Default::default()).unwrap();
            let (lo, hi) = s.into_surface().bounding_box();
            hi[0] - lo[0]
        };
        let first = heal(data.clone(), "first.stl");
        assert!(first.clean);
        assert!((size(&first.file) / size(&data) - 1.0).abs() < 1e-6);
        let second = heal(first.file.clone(), "second.stl");
        assert_eq!(size(&second.file), size(&first.file));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
