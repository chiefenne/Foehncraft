//! `engine.estimate` and `engine.report`: the cost of an engine run and the
//! numbers of its cycles (engine stage EN3, L55).

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::diag::Diagnostic;
use foehncraft_flow::engine;
use foehncraft_flow::engine_estimate::{self, EngineEstimate};
use foehncraft_flow::engine_report::{self, Options, Report};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Input of `engine.estimate`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct EstimateInput {
    /// Flow case file (TOML) with a motion bundle.
    pub case: PathBuf,
    /// Case keys to override, `key=value` (D62).
    #[serde(default)]
    pub set: Vec<String>,
    /// Output directory of an earlier run of the case (overrides
    /// `output.directory`): its measured speed gives the wall time.
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// Output of `engine.estimate`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct EstimateOutput {
    /// No diagnostic is an error.
    pub passed: bool,
    /// The estimate.
    #[schemars(with = "serde_json::Value")]
    pub estimate: EngineEstimate,
    /// ENG002, when the low-Mach form does not fit the flow through the
    /// valves.
    #[schemars(with = "Vec<serde_json::Value>")]
    pub diagnostics: Vec<Diagnostic>,
}

/// `engine.estimate`.
pub struct Estimate;

impl Tool for Estimate {
    const ID: &'static str = "engine.estimate";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "The steps, memory and wall time of an engine run over every epoch mesh of its motion bundle, and the Mach number of the flow through the valves (refused at 1 in the low-Mach form).";
    const CATEGORY: Category = Category::Engine;
    const ACTION: Action = Action::Read;
    type Input = EstimateInput;
    type Output = EstimateOutput;

    fn call(a: EstimateInput, ctx: &mut Ctx<'_>) -> Result<EstimateOutput> {
        let case = engine::load(&a.case, &a.set, &ctx.roots)?;
        case.validate()?;
        let (_, dir) = foehncraft_flow::case::output_dir(&case, &a.case, a.out);
        let e = engine_estimate::estimate(&case, &dir, &ctx.build)?;
        for l in e.lines() {
            ctx.line(&l);
        }
        Ok(EstimateOutput {
            passed: e.passed(),
            diagnostics: e.diagnostics.clone(),
            estimate: e,
        })
    }

    fn exit_code(o: &EstimateOutput) -> i32 {
        if o.passed { 0 } else { 2 }
    }
}

fn first() -> usize {
    1
}

fn yes() -> bool {
    true
}

/// Input of `engine.report`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReportInput {
    /// Output directory of a run with `[engine.cylinder]` (`engine.csv`).
    pub dir: PathBuf,
    /// Folder of the files of the report (default: `dir`).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// First cycle of the statistics and the phase averages, from 1: the
    /// cycles before it run in.
    #[serde(default = "first")]
    pub from_cycle: usize,
    /// Average the field files at the same crank angle over the cycles.
    #[serde(default = "yes")]
    pub fields: bool,
}

/// Output of `engine.report`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ReportOutput {
    /// The report, as `engine_report.json`.
    #[schemars(with = "serde_json::Value")]
    pub report: Report,
    /// The files written.
    pub files: Vec<PathBuf>,
}

/// `engine.report`.
pub struct ReportTool;

impl Tool for ReportTool {
    const ID: &'static str = "engine.report";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "The numbers of an engine run per cycle (indicated work, trapped mass, peak pressure, swirl and tumble), their statistics over the cycles, the mean cycle, phase averages of the fields, as JSON, CSV and charts.";
    const CATEGORY: Category = Category::Engine;
    const ACTION: Action = Action::WriteFiles;
    type Input = ReportInput;
    type Output = ReportOutput;

    /// The folder of the report.
    fn effects(a: &ReportInput, _: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: vec![a.out.clone().unwrap_or_else(|| a.dir.clone())],
            ..Default::default()
        })
    }

    fn call(a: ReportInput, ctx: &mut Ctx<'_>) -> Result<ReportOutput> {
        ctx.roots
            .check_read(&a.dir.join("engine.csv"), "the table of the cylinder")?;
        let out = a.out.unwrap_or_else(|| a.dir.clone());
        ctx.roots.check_write(&out)?;
        let (report, files) = engine_report::run(&Options {
            run: a.dir,
            from_cycle: a.from_cycle.max(1),
            fields: a.fields,
            out: Some(out),
        })?;
        for l in report.lines() {
            ctx.line(&l);
        }
        for f in &files {
            ctx.line(&format!("wrote {}", f.display()));
        }
        Ok(ReportOutput { report, files })
    }
}
