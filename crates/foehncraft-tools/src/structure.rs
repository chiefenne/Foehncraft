//! `structure.run`, `structure.fitclamp` and `structure.coilcurve`: the linear
//! structural solver (L53, MS5; crate `foehncraft-structure`).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_structure::case::{self, Case};
use foehncraft_structure::clamp::{self, Which};
use foehncraft_structure::coil;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The diagnostic of an error of the structural solver (its code is one of
/// `STR001` to `STR004`, registered in `foehncraft_flow::diag`).
fn diagnostic(e: foehncraft_structure::Error) -> anyhow::Error {
    let code = diag::info(e.code).map_or(diag::GENERAL, |c| c.code);
    diag::err(Diagnostic::new(code, e.message))
}

fn read_case(path: &Path, ctx: &mut Ctx<'_>) -> Result<Case> {
    ctx.roots.check_read(path, "the structural case")?;
    let text = std::fs::read_to_string(path).map_err(|e| {
        diag::err(Diagnostic::new(
            diag::CASE_FILE,
            format!("{}: {e}", path.display()),
        ))
    })?;
    let mut case = Case::from_toml(&text).map_err(diagnostic)?;
    // mesh files of solids are read relative to the case file
    case.base = Some(path.parent().map_or_else(PathBuf::new, Path::to_path_buf));
    for mesh in case.mesh_paths() {
        ctx.roots.check_read(&mesh, "the mesh of a solid")?;
    }
    for file in case.field_paths() {
        ctx.roots
            .check_read(&file, "the flow result of a temperature field")?;
    }
    Ok(case)
}

/// Input of `structure.run`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunInput {
    /// The structural case file (TOML).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

impl RunInput {
    fn name(&self, case: &Case) -> String {
        case.structure.name.clone().unwrap_or_else(|| {
            self.case
                .file_stem()
                .map_or("structure".into(), |s| s.to_string_lossy().into_owned())
        })
    }

    fn dir(&self, case: &Case) -> PathBuf {
        self.out
            .clone()
            .unwrap_or_else(|| PathBuf::from("output").join(self.name(case)))
    }
}

/// `structure.run`.
pub struct Run;

impl Tool for Run {
    const ID: &'static str = "structure.run";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Run a structural case (beams, shells, quadratic solids from Gmsh or a block, clamp springs, temperatures given or mapped from a flow result, contact with rigid seats and stops; static, modal and transient analyses) and write `result.json`, `structure.vtk` and, for a transient, `transient.csv`; returns the result.";
    const CATEGORY: Category = Category::Structure;
    const ACTION: Action = Action::StartRun;
    type Input = RunInput;
    type Output = serde_json::Value;

    fn call(a: RunInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let c = read_case(&a.case, ctx)?;
        let name = a.name(&c);
        let dir = a.dir(&c);
        ctx.roots.check_write(&dir)?;
        let out = case::run(&c).map_err(diagnostic)?;
        let json = out.to_json(&name);
        std::fs::create_dir_all(&dir)?;
        std::fs::write(
            dir.join("result.json"),
            serde_json::to_string_pretty(&json)? + "\n",
        )?;
        if let Some(csv) = out.to_csv() {
            std::fs::write(dir.join("transient.csv"), csv)?;
        }
        if let Some(sol) = &out.solidified {
            std::fs::write(dir.join("solidification.csv"), sol.to_csv())?;
            if c.output.vtk {
                for state in &sol.states {
                    std::fs::write(
                        dir.join(format!("solidification_{:05}.vtk", state.step)),
                        out.state_to_vtk(&name, state),
                    )?;
                }
            }
            if let Some(r) = sol.rows.last() {
                ctx.line(&format!(
                    "{name}: {} steps of solidification, solid {:.1} %, largest von Mises stress \
                     {:.4e} Pa, largest principal stress {:.4e} Pa",
                    sol.rows.len(),
                    100.0 * r.solid_fraction,
                    r.max_von_mises,
                    r.max_principal
                ));
            }
        }
        if c.output.vtk {
            std::fs::write(dir.join("structure.vtk"), out.to_vtk(&name))?;
        }
        if let Some(m) = &out.modal {
            ctx.line(&format!(
                "{name}: {} modes, Sturm check {}",
                m.modes.len(),
                if m.sturm.ok() { "passed" } else { "FAILED" }
            ));
            for (i, mo) in m.modes.iter().enumerate() {
                ctx.line(&format!("  mode {:>3}  {:>14.6} Hz", i + 1, mo.frequency()));
            }
        }
        if out.statics.is_some() {
            ctx.line(&format!(
                "{name}: static, largest displacement {:.6e} m",
                json["static"]["max_displacement"]["value"]
                    .as_f64()
                    .unwrap_or(0.0)
            ));
        }
        ctx.line(&format!("results in {}", dir.display()));
        Ok(json)
    }

    fn effects(a: &RunInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let c = read_case(&a.case, ctx)?;
        Ok(Effects {
            writes: vec![a.dir(&c)],
            ..Default::default()
        })
    }
}

/// Input of `structure.fitclamp`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FitInput {
    /// The structural case file (TOML) with the clamp.
    pub case: PathBuf,
    /// The clamp, by its place in `[[clamps]]` (from 0).
    #[serde(default)]
    pub clamp: usize,
    /// The spring to fit: `rotation` (about the clamp line) or
    /// `translation` (along the normal); the other keeps its case value.
    #[serde(default = "rotation")]
    pub spring: String,
    /// The mode whose frequency was measured (from 1).
    #[serde(default = "one")]
    pub mode: usize,
    /// The measured natural frequency (Hz).
    pub frequency: f64,
}

fn rotation() -> String {
    "rotation".into()
}
fn one() -> usize {
    1
}

/// `structure.fitclamp`.
pub struct FitClamp;

impl Tool for FitClamp {
    const ID: &'static str = "structure.fitclamp";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Fit the clamp spring per length (D290) so that a mode of the structural case has a measured natural frequency.";
    const CATEGORY: Category = Category::Structure;
    const ACTION: Action = Action::Read;
    type Input = FitInput;
    type Output = clamp::Fit;

    fn call(a: FitInput, ctx: &mut Ctx<'_>) -> Result<clamp::Fit> {
        let c = read_case(&a.case, ctx)?;
        let which = match a.spring.as_str() {
            "rotation" => Which::Rotation,
            "translation" => Which::Translation,
            s => {
                return Err(diag::err(Diagnostic::new(
                    diag::TOOL_INPUT,
                    format!("`spring` is `rotation` or `translation`, not `{s}`"),
                )));
            }
        };
        let f = clamp::fit(&c, a.clamp, which, a.mode, a.frequency).map_err(diagnostic)?;
        ctx.line(&format!(
            "clamp {} {}: k = {:.6e} per metre of clamp line ({:.6e} in total), mode {} at {:.6} Hz (rigid clamp {:.6} Hz), {} modal solves",
            a.clamp, a.spring, f.k_per_length, f.k_total, a.mode, f.frequency, f.frequency_rigid, f.evaluations
        ));
        Ok(f)
    }
}

/// Output of `structure.coilcurve`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CoilOutput {
    /// The points: deflection from the free length (m), force (N), nodes of
    /// the wire on the base and on the moving plate.
    pub points: Vec<(f64, f64, [usize; 2])>,
    /// The stiffness at the free length (N/m).
    pub stiffness: f64,
    /// G d⁴/(8 D³ n) of the text books, for a cone with the mean of D³
    /// (N/m; round wire).
    pub textbook: Option<f64>,
    /// The deflection at which two coils touch (m), if they do.
    pub closing: Option<f64>,
    /// Length of the wire (m).
    pub wire_length: f64,
    /// Mass of the wire (kg).
    pub mass: f64,
    /// The share of the mass that moves with the plate.
    pub mass_share: f64,
    /// The files written.
    pub files: Vec<PathBuf>,
}

/// `structure.coilcurve`.
pub struct CoilCurve;

impl Tool for CoilCurve {
    const ID: &'static str = "structure.coilcurve";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "The force of a coil spring (`[[beams]]` with `helix`, cylindrical or conical) over its deflection by beam elements, with coils that land on the base plate one after another; writes `spring_curve.csv`, the spring as a table for a body (`spring.toml`), the shapes of the wire (`spring_shapes.json`) and `result.json`.";
    const CATEGORY: Category = Category::Structure;
    const ACTION: Action = Action::StartRun;
    type Input = RunInput;
    type Output = CoilOutput;

    fn call(a: RunInput, ctx: &mut Ctx<'_>) -> Result<CoilOutput> {
        let c = read_case(&a.case, ctx)?;
        let (name, dir) = (a.name(&c), a.dir(&c));
        ctx.roots.check_write(&dir)?;
        let k = coil::curve(&c).map_err(diagnostic)?;
        std::fs::create_dir_all(&dir)?;
        let shapes = serde_json::json!({
            "format": "foehncraft.spring-shapes",
            "format_version": 1,
            "installed": k.installed,
            "half_height": k.half_height,
            "deflections": k.points.iter().map(|p| p.deflection).collect::<Vec<_>>(),
            "shapes": k.shapes,
        });
        let mut out = CoilOutput {
            points: k
                .points
                .iter()
                .map(|p| (p.deflection, p.force, p.landed))
                .collect(),
            stiffness: k.stiffness,
            textbook: k.textbook,
            closing: k.closing,
            wire_length: k.wire[0],
            mass: k.wire[1],
            mass_share: k.mass_share,
            files: Vec::new(),
        };
        for (file, text) in [
            ("spring_curve.csv", k.to_csv()),
            ("spring.toml", k.to_spring(&name)),
            ("spring_shapes.json", serde_json::to_string(&shapes)? + "\n"),
        ] {
            let path = dir.join(file);
            std::fs::write(&path, text)?;
            out.files.push(path);
        }
        let path = dir.join("result.json");
        out.files.push(path.clone());
        std::fs::write(&path, serde_json::to_string_pretty(&out)? + "\n")?;
        ctx.line(&format!(
            "{name}: {:.6e} N/m at the free length{}, {:.4e} N at {:.4e} m{}",
            k.stiffness,
            k.textbook
                .map_or_else(String::new, |t| format!(" (text book {t:.6e} N/m)")),
            k.points.last().map_or(0.0, |p| p.force),
            k.points.last().map_or(0.0, |p| p.deflection),
            if k.closing.is_some() {
                ", where two coils touch"
            } else {
                ""
            }
        ));
        ctx.line(&format!("results in {}", dir.display()));
        Ok(out)
    }

    fn effects(a: &RunInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let c = read_case(&a.case, ctx)?;
        Ok(Effects {
            writes: vec![a.dir(&c)],
            ..Default::default()
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::{Ctx, call};
    use foehncraft_flow::diag;
    use foehncraft_flow::engine::BuildInfo;
    use serde_json::json;
    use std::path::PathBuf;

    fn root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
    }

    #[test]
    fn structure_codes_are_registered() {
        use foehncraft_structure::codes;
        for c in [codes::CASE, codes::SINGULAR, codes::MODES, codes::FIT] {
            assert!(
                diag::info(c).is_some(),
                "{c} is not in foehncraft_flow::diag"
            );
        }
    }

    #[test]
    fn a_coil_writes_its_curve_and_the_spring_of_a_body() {
        let tmp = std::env::temp_dir().join(format!("foehn-coil-{}", std::process::id()));
        let mut ctx = Ctx::new(BuildInfo::default());
        let case = root().join("examples/cases/structure/relief_valve_coil.toml");
        let r = call(
            "structure.coilcurve",
            json!({"case": case, "out": tmp}),
            &mut ctx,
        );
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        assert_eq!(r.result["points"].as_array().map(Vec::len), Some(65));
        for f in [
            "spring_curve.csv",
            "spring.toml",
            "spring_shapes.json",
            "result.json",
        ] {
            assert!(tmp.join(f).is_file(), "{f}");
        }
        let spring = std::fs::read_to_string(tmp.join("spring.toml")).unwrap();
        assert!(spring.contains("type = \"table\""), "{spring}");
        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn catalogue_cases_run_and_the_fit_matches() {
        let tmp = std::env::temp_dir().join(format!("foehn-structure-{}", std::process::id()));
        let mut ctx = Ctx::new(BuildInfo::default());
        for name in [
            "reed_beam",
            "reed_beam_clamp_springs",
            "reed_plate",
            "reed_plate_pulse",
            "reed_plate_hot",
            "reed_stop",
            "reed_valve_stop",
        ] {
            let case = root().join(format!("examples/cases/structure/{name}.toml"));
            let out = tmp.join(name);
            let r = call("structure.run", json!({"case": case, "out": out}), &mut ctx);
            assert_eq!(r.status, "finished", "{name}: {:?}", r.diagnostics);
            let res = &r.result;
            if !res["modal"].is_null() {
                assert_eq!(res["modal"]["sturm"]["ok"], true, "{name}");
            }
            assert!(out.join("structure.vtk").is_file());
            assert_eq!(
                out.join("transient.csv").is_file(),
                name == "reed_plate_pulse" || name == "reed_valve_stop"
            );
            if name == "reed_valve_stop" {
                // the reed reaches its stop and lands on its seat
                let c = &res["transient"]["contact"];
                assert!(c["penetration"].as_f64().unwrap() < 1e-8);
                for p in 0..2 {
                    let f = c["planes"][p]["force"].as_array().unwrap();
                    assert!(f.iter().any(|v| v.as_f64().unwrap() > 1.0), "{p}");
                }
            }
            if name == "reed_stop" {
                // the curved stop read from its Gmsh file next to the case
                assert_eq!(res["solid_elements"], 160);
                let vm = res["static"]["max_von_mises"]["value"].as_f64().unwrap();
                assert!(vm > 2.0e8 && vm < 2.5e8, "{vm}");
                continue;
            }
            let rigid = res["clamps"][0]["rotation"]["rigid"].as_bool().unwrap();
            assert_eq!(rigid, name == "reed_beam" || name == "reed_plate_hot");
        }
        // the fit of examples/cases/tools/structure_fit_clamp.json
        let case = root().join("examples/cases/structure/reed_beam_clamp_springs.toml");
        let r = call(
            "structure.fitclamp",
            json!({"case": case, "frequency": 150.0}),
            &mut ctx,
        );
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        let f = r.result["frequency"].as_f64().unwrap();
        assert!((f - 150.0).abs() < 1e-6, "{f}");
        // a clamp along a shell edge fits the same way
        let plate = root().join("examples/cases/structure/reed_plate.toml");
        let r = call(
            "structure.fitclamp",
            json!({"case": plate, "frequency": 150.0}),
            &mut ctx,
        );
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        let f = r.result["frequency"].as_f64().unwrap();
        assert!((f - 150.0).abs() < 1e-6, "{f}");
        // above the rigid clamp: STR004
        let r = call(
            "structure.fitclamp",
            json!({"case": case, "frequency": 400.0}),
            &mut ctx,
        );
        assert_eq!(r.diagnostics[0].code, "STR004");
        let _ = std::fs::remove_dir_all(&tmp);
    }
}
