//! `adjoint.*` and `gradient.check`: derivatives of the monitors of a case
//! by numbers of the same case (L17).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::adjoint::run::{self, CheckReport, Host, Report, Request};
use foehncraft_flow::case::{FlowCase, apply_set, output_dir};
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::engine;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;
use std::sync::atomic::Ordering;
use std::time::Instant;

/// Input of the adjoint tools: a flow case with its overrides.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AdjointInput {
    /// Flow case file (TOML).
    pub case: PathBuf,
    /// Case keys to override, `key=value` with a TOML value, in order (D62).
    #[serde(default)]
    pub set: Vec<String>,
    /// Objectives: names of monitors (`[adjoint] objectives` without them).
    #[serde(default)]
    pub objectives: Vec<String>,
    /// Parameters: keys of the case with a number or a list of numbers
    /// (`[adjoint] parameters` without them).
    #[serde(default)]
    pub parameters: Vec<String>,
    /// Output directory of `adjoint.solve` (overrides `output.directory`).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// CPU threads (overrides `run.threads`).
    #[serde(default)]
    pub threads: Option<usize>,
    /// Do not write the fields file.
    #[serde(default)]
    pub no_vtkhdf: bool,
}

impl AdjointInput {
    /// Reads the case inside the roots, with `more` overrides at the end.
    fn load(&self, ctx: &engine::Roots, more: &[String]) -> Result<FlowCase> {
        let sets: Vec<String> = self.set.iter().chain(more).cloned().collect();
        let mut c = engine::load(&self.case, &sets, ctx)?;
        if self.threads.is_some() {
            c.run.threads = self.threads;
        }
        if self.no_vtkhdf {
            c.output.vtkhdf = false;
        }
        Ok(c)
    }

    /// The text of the case with its overrides.
    fn table(&self) -> Result<toml::Table> {
        let mut t: toml::Table = toml::from_str(&std::fs::read_to_string(&self.case)?)?;
        for s in &self.set {
            apply_set(&mut t, s)?;
        }
        Ok(t)
    }

    /// Calls `f` with the case, inside the wall time of `[run.limits]` and
    /// the stop requests of the host.
    fn with<R>(
        &self,
        ctx: &mut Ctx<'_>,
        f: impl FnOnce(&Request, &mut Host) -> Result<R>,
    ) -> Result<R> {
        let roots = ctx.roots.clone();
        let case = self.load(&roots, &[])?;
        let table = self.table()?;
        let limit = case.run.limits.max_wall_time;
        let start = Instant::now();
        let stop = ctx.interrupts.stop_flag();
        let request = Request {
            objectives: self.objectives.clone(),
            parameters: self.parameters.clone(),
        };
        f(
            &request,
            &mut Host {
                read: &|more| self.load(&roots, more),
                table: &table,
                log: &mut |l| ctx.line(l),
                stop: &|| {
                    if stop.load(Ordering::SeqCst) != 0 {
                        return Some("on request".into());
                    }
                    limit
                        .filter(|&t| start.elapsed().as_secs_f64() >= t)
                        .map(|t| format!("the wall-time limit of {t} s ([run.limits])"))
                },
            },
        )
    }
}

/// `adjoint.solve`.
pub struct Solve;

impl Tool for Solve {
    const ID: &'static str = "adjoint.solve";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Derivatives of monitors of a steady laminar case by numbers of the case (boundary values, properties, constants) with one adjoint solve per monitor; writes `adjoint.json` and the sensitivity fields `adjoint.vtkhdf`.";
    const CATEGORY: Category = Category::Adjoint;
    const ACTION: Action = Action::StartRun;
    type Input = AdjointInput;
    type Output = Report;

    fn call(a: AdjointInput, ctx: &mut Ctx<'_>) -> Result<Report> {
        let case = a.load(&ctx.roots, &[])?;
        let (_, dir) = output_dir(&case, &a.case, a.out.clone());
        ctx.roots.check_write(&dir)?;
        let (mut report, mut session, fields) = a.with(ctx, run::solve)?;
        std::fs::create_dir_all(&dir)?;
        if case.output.vtkhdf {
            let file = dir.join("adjoint.vtkhdf");
            if run::write_fields(&file, &mut session, &fields)? {
                report.fields = Some("adjoint.vtkhdf".into());
            }
        }
        std::fs::write(
            dir.join("adjoint.json"),
            serde_json::to_string_pretty(&report)? + "\n",
        )?;
        ctx.line(&format!("written: {}", dir.display()));
        Ok(report)
    }

    fn effects(a: &AdjointInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let case = a.load(&ctx.roots, &[])?;
        let (_, dir) = output_dir(&case, &a.case, a.out.clone());
        let estimate = estimate_of(&case, &dir, ctx)?;
        Ok(Effects {
            writes: vec![dir],
            estimate: Some(estimate),
            limits: Some(case.run.limits),
            publishes: false,
        })
    }

    fn exit_code(r: &Report) -> i32 {
        if r.converged() { 0 } else { 2 }
    }
}

/// The estimate of the flow run with the memory of the adjoint on top.
fn estimate_of(case: &FlowCase, dir: &std::path::Path, ctx: &Ctx<'_>) -> Result<engine::Estimate> {
    let mut e = engine::estimate(case, dir, &ctx.build)?;
    e.host_memory += run::memory(e.cells, e.faces, case.adjoint.restart);
    Ok(e)
}

/// `gradient.check`.
pub struct Check;

impl Tool for Check {
    const ID: &'static str = "gradient.check";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Checks the derivatives of the adjoint on a case: against the tangent solve, a full solve in complex numbers and finite differences of full solves, for every objective and parameter; writes nothing.";
    const CATEGORY: Category = Category::Gradient;
    const ACTION: Action = Action::Read;
    type Input = AdjointInput;
    type Output = CheckReport;

    fn call(a: AdjointInput, ctx: &mut Ctx<'_>) -> Result<CheckReport> {
        if a.out.is_some() {
            return Err(diag::err(Diagnostic::new(
                diag::TOOL_INPUT,
                "gradient.check writes no files: it takes no `out`",
            )));
        }
        a.with(ctx, run::check)
    }

    fn exit_code(r: &CheckReport) -> i32 {
        if r.passed { 0 } else { 2 }
    }
}

/// The output of `adjoint.estimate`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct EstimateOutput {
    /// Cells.
    pub cells: usize,
    /// Faces.
    pub faces: usize,
    /// Host memory of the flow run (bytes).
    pub flow_memory: f64,
    /// Host memory the adjoint adds (bytes): the linearised faces, the
    /// directions of the linear solver (`[adjoint] restart`), the matrices
    /// of its preconditioner.
    pub adjoint_memory: f64,
}

/// `adjoint.estimate`.
pub struct Estimate;

impl Tool for Estimate {
    const ID: &'static str = "adjoint.estimate";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str =
        "Memory of an adjoint solve of a case, before it runs; the mesh is made or read for it.";
    const CATEGORY: Category = Category::Adjoint;
    const ACTION: Action = Action::Read;
    type Input = AdjointInput;
    type Output = EstimateOutput;

    fn call(a: AdjointInput, ctx: &mut Ctx<'_>) -> Result<EstimateOutput> {
        let case = a.load(&ctx.roots, &[])?;
        let (_, dir) = output_dir(&case, &a.case, a.out.clone());
        let flow = engine::estimate(&case, &dir, &ctx.build)?;
        let out = EstimateOutput {
            cells: flow.cells,
            faces: flow.faces,
            flow_memory: flow.host_memory,
            adjoint_memory: run::memory(flow.cells, flow.faces, case.adjoint.restart),
        };
        ctx.line(&format!(
            "{} cells: flow {:.0} MB, adjoint {:.0} MB more",
            out.cells,
            out.flow_memory / 1e6,
            out.adjoint_memory / 1e6
        ));
        Ok(out)
    }
}
