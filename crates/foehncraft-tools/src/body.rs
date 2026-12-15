//! `body.run` and `body.spring_curve`: bodies with one degree of freedom
//! moved by forces and their spring laws (relief valve stage RV1, MS2
//! core; crate `foehncraft-structure`, module `body`).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::expr::{self, Env, Scalar, TableSection, Vars};
use foehncraft_structure::body::run::{self, Case, Restart};
use foehncraft_structure::body::spring::ForceFn;
use foehncraft_structure::body::{Body, no_flow};
use foehncraft_structure::{Error, codes};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// The diagnostic of an error of a body (code `BOD001`, registered in
/// `foehncraft_flow::diag`).
fn diagnostic(e: Error) -> anyhow::Error {
    let code = diag::info(e.code).map_or(diag::GENERAL, |c| c.code);
    diag::err(Diagnostic::new(code, e.message))
}

/// A body case read, with the environment of its expressions.
struct Loaded {
    case: Case,
    env: Env,
}

fn read_case(path: &Path, ctx: &mut Ctx<'_>) -> Result<Loaded> {
    ctx.roots.check_read(path, "the body case")?;
    let text = std::fs::read_to_string(path).map_err(|e| {
        diag::err(Diagnostic::new(
            diag::CASE_FILE,
            format!("{}: {e}", path.display()),
        ))
    })?;
    let case = Case::from_toml(&text).map_err(diagnostic)?;
    let bad = |what: &str, e: String| {
        diag::err(Diagnostic::new(
            diag::CASE_UNKNOWN_KEY,
            format!("[{what}]: {e}"),
        ))
    };
    let constants: BTreeMap<String, Scalar> = toml::Value::Table(case.constants.clone())
        .try_into()
        .map_err(|e: toml::de::Error| bad("constants", e.to_string()))?;
    let mut tables: BTreeMap<String, TableSection> = toml::Value::Table(case.tables.clone())
        .try_into()
        .map_err(|e: toml::de::Error| bad("tables", e.to_string()))?;
    let dir = path.parent().map_or_else(PathBuf::new, Path::to_path_buf);
    expr::resolve_paths(&mut tables, &dir);
    for (name, t) in &mut tables {
        if let Some(f) = &t.file {
            ctx.roots.check_read(f, "the table file")?;
        }
        t.load(name)?;
    }
    let env = Env::new(&constants, &tables)?;
    Ok(Loaded { case, env })
}

/// The expressions of a body: `x` is the lift, `v` the velocity, `t` the
/// time, with the case's constants and tables.
fn compiler(env: &Env) -> impl Fn(&str, &str) -> Result<ForceFn, Error> + '_ {
    let env = env.with_fields(vec!["v".into()]);
    move |key: &str, src: &str| {
        let p = expr::compile(src, &env, Vars::X.with(Vars::T).with(Vars::FIELDS), key)
            .map_err(|e| Error::new(codes::BODY, format!("{key}: {e:#}")))?;
        let p = Arc::new(p);
        let f: ForceFn = Arc::new(move |x, v, t| p.eval_vars(&[x, 0.0, 0.0, t, v]));
        Ok(f)
    }
}

/// Input of `body.run`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunInput {
    /// The body case file (TOML: `[run]`, `[[bodies]]`, optional
    /// `[constants]` and `[tables]`).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// Continue from this restart file (`restart.json` of an earlier run).
    #[serde(default)]
    pub restart: Option<PathBuf>,
}

impl RunInput {
    fn name(&self, case: &Case) -> String {
        case.run.name.clone().unwrap_or_else(|| {
            self.case
                .file_stem()
                .map_or("bodies".into(), |s| s.to_string_lossy().into_owned())
        })
    }

    fn dir(&self, case: &Case) -> PathBuf {
        self.out
            .clone()
            .unwrap_or_else(|| PathBuf::from("output").join(self.name(case)))
    }
}

/// `body.run`.
pub struct Run;

impl Tool for Run {
    const ID: &'static str = "body.run";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Run bodies with one degree of freedom (translation or hinge) under the loads of a body case, without flow: spring library (linear, progressive, conical, table, expression, damper, Coulomb friction, block length, series and parallel), seat and stop with restitution, latch; writes `<body>.csv`, `result.json` and `restart.json`; returns the result.";
    const CATEGORY: Category = Category::Body;
    const ACTION: Action = Action::StartRun;
    type Input = RunInput;
    type Output = serde_json::Value;

    fn call(a: RunInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let l = read_case(&a.case, ctx)?;
        let name = a.name(&l.case);
        let dir = a.dir(&l.case);
        ctx.roots.check_write(&dir)?;
        let restart: Option<Restart> = match &a.restart {
            None => None,
            Some(p) => {
                ctx.roots.check_read(p, "the restart file")?;
                let text = std::fs::read_to_string(p)?;
                Some(serde_json::from_str(&text).map_err(|e| {
                    diag::err(Diagnostic::new(
                        codes::BODY,
                        format!("{}: not a body restart file: {e}", p.display()),
                    ))
                })?)
            }
        };
        let comp = compiler(&l.env);
        let out = run::run(&l.case, &comp, restart.as_ref()).map_err(diagnostic)?;
        let json = out.to_json(&name);
        std::fs::create_dir_all(&dir)?;
        for (b, h) in out.bodies.iter().zip(&out.histories) {
            std::fs::write(dir.join(format!("{}.csv", b.name)), &h.csv)?;
        }
        std::fs::write(
            dir.join("result.json"),
            serde_json::to_string_pretty(&json)? + "\n",
        )?;
        std::fs::write(
            dir.join("restart.json"),
            serde_json::to_string_pretty(&out.restart())? + "\n",
        )?;
        for (b, h) in out.bodies.iter().zip(&out.histories) {
            let s = &b.state;
            let off = h
                .events
                .iter()
                .find(|e| e.kind == "lift-off")
                .map_or("no lift-off".to_string(), |e| {
                    format!("lift-off at {:.6e} s", e.time)
                });
            ctx.line(&format!(
                "{}: {off}, max lift {:.6e}, end lift {:.6e} ({:?}), {} impacts, ledger defect {:.1e}",
                b.name, h.max_lift, s.lift, s.mode, s.impacts, h.ledger_defect
            ));
        }
        ctx.line(&format!("results in {}", dir.display()));
        Ok(json)
    }

    fn effects(a: &RunInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let l = read_case(&a.case, ctx)?;
        Ok(Effects {
            writes: vec![a.dir(&l.case)],
            ..Default::default()
        })
    }
}

fn default_points() -> usize {
    41
}

/// Input of `body.spring_curve`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CurveInput {
    /// The body case file (TOML with `[[bodies]]`).
    pub case: PathBuf,
    /// The body (default: the first).
    #[serde(default)]
    pub body: Option<String>,
    /// Number of points from the seat to the stop (default 41).
    #[serde(default = "default_points")]
    pub points: usize,
    /// Write the curve as CSV to this file.
    #[serde(default)]
    pub csv: Option<PathBuf>,
}

/// One point of a spring curve.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CurvePoint {
    /// Lift (m or rad).
    pub lift: f64,
    /// Elastic force (N or N·m).
    pub force: f64,
    /// Stiffness dF/dx.
    pub stiffness: f64,
}

/// Output of `body.spring_curve`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct CurveOutput {
    /// The body.
    pub body: String,
    /// Seat.
    pub seat: f64,
    /// Stop (the smaller of the given stop and the block of the springs).
    pub stop: f64,
    /// Lift at which the springs are solid, if any.
    pub block: Option<f64>,
    /// Elastic force at the seat (the preload).
    pub preload: f64,
    /// The curve.
    pub points: Vec<CurvePoint>,
    /// The case load at the start state, for a pop-off check (N).
    pub start_load: f64,
}

/// `body.spring_curve`.
pub struct SpringCurve;

impl Tool for SpringCurve {
    const ID: &'static str = "body.spring_curve";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Print the spring law of a body of a case before any run: elastic force and stiffness from the seat to the stop, the preload and the block (solid) lift; optionally as CSV.";
    const CATEGORY: Category = Category::Body;
    const ACTION: Action = Action::Read;
    type Input = CurveInput;
    type Output = CurveOutput;

    fn call(a: CurveInput, ctx: &mut Ctx<'_>) -> Result<CurveOutput> {
        let l = read_case(&a.case, ctx)?;
        let sec = match &a.body {
            None => &l.case.bodies[0],
            Some(n) => l
                .case
                .bodies
                .iter()
                .find(|b| b.name == *n)
                .ok_or_else(|| {
                    diag::err(Diagnostic::new(
                        codes::BODY,
                        format!("no body `{n}` in the case"),
                    ))
                })?,
        };
        let comp = compiler(&l.env);
        let b = Body::build(sec, &comp).map_err(diagnostic)?;
        let pts = run::spring_curve(&b, a.points);
        if let Some(p) = &a.csv {
            ctx.roots.check_write(p)?;
            let mut s = String::from("lift,force,stiffness\n");
            for q in &pts {
                s.push_str(&format!("{:.9e},{:.9e},{:.9e}\n", q[0], q[1], q[2]));
            }
            if let Some(d) = p.parent() {
                std::fs::create_dir_all(d)?;
            }
            std::fs::write(p, s)?;
        }
        ctx.line(&format!(
            "{}: seat {}, stop {}{}",
            b.name,
            b.seat,
            b.stop,
            b.law
                .block()
                .map_or(String::new(), |x| format!(", solid at lift {}", b.seat + x))
        ));
        ctx.line("        lift         force     stiffness");
        for q in &pts {
            ctx.line(&format!("{:12.6e}  {:12.6e}  {:12.6e}", q[0], q[1], q[2]));
        }
        let f = b.forces(&no_flow);
        Ok(CurveOutput {
            body: b.name.clone(),
            seat: b.seat,
            stop: b.stop,
            block: b.law.block().map(|x| b.seat + x),
            preload: b.law.spring(0.0),
            points: pts
                .iter()
                .map(|q| CurvePoint {
                    lift: q[0],
                    force: q[1],
                    stiffness: q[2],
                })
                .collect(),
            start_load: f.load,
        })
    }

    fn effects(a: &CurveInput, _ctx: &mut Ctx<'_>) -> Result<Effects> {
        Ok(Effects {
            writes: a.csv.iter().cloned().collect(),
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

    #[test]
    fn body_code_is_registered() {
        assert!(diag::info(foehncraft_structure::codes::BODY).is_some());
    }

    #[test]
    fn the_pop_off_case_runs_through_the_tool() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let tmp = std::env::temp_dir().join(format!("foehn-body-{}", std::process::id()));
        let mut ctx = Ctx::new(BuildInfo::default());
        let case = root.join("examples/cases/body/relief_plate_pop_off.toml");
        let r = call("body.run", json!({"case": case, "out": tmp}), &mut ctx);
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        assert_eq!(r.result["format"], "foehncraft.body-result");
        assert!(tmp.join("relief_plate.csv").is_file());
        assert!(tmp.join("restart.json").is_file());
        let off = r.result["bodies"][0]["first_lift_off"].as_f64().unwrap();
        // preload 1.5e4 N on 0.05 m², ramp 1e7 Pa/s: 0.03 s
        assert!((off - 0.03).abs() < 1e-12, "{off}");
        let c = call("body.spring_curve", json!({"case": case, "points": 5}), &mut ctx);
        assert_eq!(c.status, "finished", "{:?}", c.diagnostics);
        assert_eq!(c.result["preload"].as_f64().unwrap(), 1.5e4);
    }
}
