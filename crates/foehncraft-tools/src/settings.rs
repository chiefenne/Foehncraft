//! `study.settings`: which solver settings run a case fastest at the same
//! answer (D566).
//!
//! The search runs a flow case many times with other values of case keys
//! (relaxation, linear tolerances, multigrid reuse, pseudo-time step, the
//! stopping tolerance, ...) and measures two things for every candidate:
//! what the run costs (wall time, outer iterations) and how far its answer
//! (monitors, boundary values, integrals) lies from a reference run of the
//! same case with tight tolerances. The result is the Pareto front of cost
//! against deviation, the fastest candidate whose answer is the reference's
//! within `accept`, the effect of every single setting, and, with
//! `transfer`, the proof that the gain holds on a finer mesh.
//!
//! The parts:
//!
//! 1. **Validator.** Every candidate is read as a case the way a run reads
//!    it before it may cost a run; a combination the case file refuses is
//!    recorded as `invalid` with its diagnostic.
//! 2. **Reference and baseline.** The reference is the case with tight
//!    tolerances; the baseline is the case as it is. A candidate is stopped
//!    at `cap` times the cost of the baseline.
//! 3. **Screening.** One setting changes at a time, nearest values first:
//!    this is the table of effects.
//! 4. **Search.** The best single changes together, then generations of
//!    offspring of the evaluated candidates (`foehncraft_opt::levels`,
//!    ranks and crowding of `foehncraft_opt::pareto`), never a candidate
//!    twice, until the budget of `evaluations` is spent.
//! 5. **Check on a finer mesh.** The reference, the baseline and the
//!    recommended settings run again with the overrides of `transfer`.
//!
//! The search is deterministic for a given `seed` when the cost is counted
//! in iterations; wall times vary from run to run, so with `wall-time` a
//! gain below `noise` does not count.

use crate::case::FlowInput;
use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::{Context, Result};
use foehncraft_core::rng;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::engine::{self, RunOptions, Status};
use foehncraft_flow::plot;
use foehncraft_opt::{levels, pareto};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Format name of `settings.json`.
pub const FORMAT: &str = "foehncraft.settings-search";
/// Version of the format.
pub const FORMAT_VERSION: u32 = 1;

/// One setting of the search: a case key and the values it may take.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Parameter {
    /// Dotted case key, as `--set` takes it (`solver.momentum.relaxation`).
    pub key: String,
    /// The values to try (numbers, strings or true/false), in ascending
    /// order for numbers. The value of the case itself is added when it is
    /// not among them.
    pub values: Vec<Value>,
}

/// What a candidate is measured by.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Objective {
    /// Wall time of the run in s (setup included).
    WallTime,
    /// Outer iterations of a steady run; of a transient run the outer
    /// iterations of all time steps.
    Iterations,
    /// Iterations of the linear solvers of all equations, summed over the
    /// run (the same on every machine).
    LinearIterations,
    /// Largest deviation of a monitored quantity from the reference run,
    /// relative to the scale of its group.
    Deviation,
}

impl Objective {
    fn name(self) -> &'static str {
        match self {
            Self::WallTime => "wall-time",
            Self::Iterations => "iterations",
            Self::LinearIterations => "linear-iterations",
            Self::Deviation => "deviation",
        }
    }
}

/// A quantity of the answer chosen by name.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MonitorChoice {
    /// Name of the quantity as the report lists it (`monitor.torque`,
    /// `boundary.outlet.mean_pressure`, `kinetic_energy`,
    /// `scalar.temperature.max`); a `*` at the end takes every quantity
    /// that starts so.
    pub name: String,
    /// The size a deviation of this quantity is measured against (default:
    /// the scale of its group in the reference run).
    #[serde(default)]
    pub scale: Option<f64>,
}

/// Input of `study.settings`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SettingsInput {
    /// Flow case file (TOML).
    pub case: PathBuf,
    /// Case keys to override in every run of the search, `key=value` (a
    /// coarser mesh, fewer time steps).
    #[serde(default)]
    pub set: Vec<String>,
    /// The settings to search. Empty: the usual settings of the algorithm
    /// of the case (steady segregated, steady coupled or transient).
    #[serde(default)]
    pub parameters: Vec<Parameter>,
    /// The answer: the quantities whose deviation from the reference
    /// counts. Empty: the `[[monitor]]` entries of the case when it has
    /// any, else the boundary values, the kinetic energy and the scalars.
    #[serde(default)]
    pub monitors: Vec<MonitorChoice>,
    /// The budget: the number of candidate runs after the baseline. The
    /// search does not start without it (D198, D210).
    #[serde(default)]
    pub evaluations: Option<usize>,
    /// Largest wall time of the whole search in s; no new candidate starts
    /// after it.
    #[serde(default)]
    pub max_wall_time: Option<f64>,
    /// Cell-hours all runs of the search may spend together
    /// (`[run.limits] study_cell_hours` of every run, D198).
    #[serde(default)]
    pub cell_hours: Option<f64>,
    /// The objectives, the cost first (default `wall-time` and
    /// `deviation`): `wall-time`, `iterations`, `linear-iterations`,
    /// `deviation`.
    #[serde(default)]
    pub objectives: Vec<Objective>,
    /// The deviation up to which a candidate has the same answer as the
    /// reference (default 1e-3). Where the baseline itself deviates more,
    /// its own deviation is the bar.
    #[serde(default)]
    pub accept: Option<f64>,
    /// A candidate is stopped at this multiple of the cost of the baseline
    /// (default 1.5).
    #[serde(default)]
    pub cap: Option<f64>,
    /// The part of the cost of the baseline that a gain must exceed to
    /// count (default 0.05 for `wall-time`, 0 for counted costs).
    #[serde(default)]
    pub noise: Option<f64>,
    /// The gain the search is asked for, as a part of the cost of the
    /// baseline (default 0.2); `passed` says whether it was reached, on the
    /// finer mesh too when `transfer` is given.
    #[serde(default)]
    pub min_gain: Option<f64>,
    /// Candidates per generation of the search (default 8).
    #[serde(default)]
    pub population: Option<usize>,
    /// Seed of the random numbers of the search (default 1).
    #[serde(default)]
    pub seed: Option<u64>,
    /// Runs of the baseline and of every candidate on the front for the
    /// wall time; the median counts (default 1).
    #[serde(default)]
    pub repeats: Option<usize>,
    /// Case keys of the reference run, `key=value`, on top of `set`.
    /// Empty: the stopping tolerance times 10⁻² and three times the
    /// iterations (steady), or linear tolerances of 10⁻¹⁰ and one more
    /// pressure correction (transient).
    #[serde(default)]
    pub reference: Vec<String>,
    /// Case keys of the finer mesh, `key=value`, on top of `set`: the
    /// reference, the baseline and the recommended settings run again with
    /// them. Empty: no such check.
    #[serde(default)]
    pub transfer: Vec<String>,
    /// CPU threads of every run (overrides `run.threads`).
    #[serde(default)]
    pub threads: Option<usize>,
    /// Output directory (default `output/settings-search`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// A search file in TOML: the input under `[search]`.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SearchFile {
    search: SettingsInput,
}

impl SettingsInput {
    /// Reads a search file: JSON (the input itself, by the extension
    /// `.json`) or TOML with the input as its `[search]` table. Paths in
    /// it are relative to the working directory, as on the command line.
    pub fn from_file(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|e| {
            diag::err(Diagnostic::new(
                diag::CASE_FILE,
                format!("the search file {}: {e}", path.display()),
            ))
        })?;
        let json = path.extension().is_some_and(|e| e == "json");
        let parsed: std::result::Result<Self, String> = if json {
            serde_json::from_str(&text).map_err(|e| e.to_string())
        } else {
            toml::from_str::<SearchFile>(&text)
                .map(|f| f.search)
                .map_err(|e| e.to_string())
        };
        parsed.map_err(|e| {
            input_error(format!(
                "the search file {}: {}",
                path.display(),
                e.trim_end()
            ))
        })
    }
}

/// A setting with its values, as searched.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ParameterOut {
    /// Case key.
    pub key: String,
    /// The values, as `--set` takes them; `default` where the case leaves
    /// the key to the solver.
    pub values: Vec<String>,
    /// Index of the value of the case itself.
    pub baseline: usize,
}

/// A quantity of the answer.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct QuantityOut {
    /// Name.
    pub name: String,
    /// Group it shares a scale with (a unit or a kind).
    pub group: String,
    /// Value in the reference run.
    pub reference: f64,
    /// What a deviation is measured against.
    pub scale: f64,
}

/// One run of the search.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct RunOut {
    /// `ok`, `not-converged`, `capped`, `failed-checks` (a check of the
    /// case fails that the case as it is passes), `new-warning` (the run
    /// warns of something the case as it is does not), `failed` or
    /// `invalid`.
    pub status: String,
    /// Wall time in s (the median of the repeats).
    pub seconds: Option<f64>,
    /// Outer iterations.
    pub iterations: Option<u64>,
    /// Iterations of the linear solvers.
    pub linear_iterations: Option<u64>,
    /// Cells of the mesh.
    pub cells: Option<u64>,
    /// Largest deviation from the reference.
    pub deviation: Option<f64>,
    /// The quantity with the largest deviation.
    pub worst: Option<String>,
    /// Why it did not run or did not finish.
    pub note: Option<String>,
    /// The first check of the case that the run fails, if any.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub checks: Option<String>,
    /// The codes of the warnings of the run.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    /// Its output directory.
    pub dir: Option<PathBuf>,
}

/// A candidate.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Candidate {
    /// Number, 0 for the baseline.
    pub id: usize,
    /// Where it comes from: `baseline`, `screening`, `combined` or
    /// `generation N`.
    pub origin: String,
    /// The index of the value of every parameter.
    pub design: Vec<usize>,
    /// Its overrides against the baseline, `key=value`.
    pub set: Vec<String>,
    /// The run.
    #[serde(flatten)]
    pub run: RunOut,
    /// Rank among the candidates that ran to the end (0: on the front).
    pub rank: Option<usize>,
}

/// The effect of one setting changed alone.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Effect {
    /// Case key.
    pub key: String,
    /// The value.
    pub value: String,
    /// The candidate that ran it.
    pub candidate: usize,
    /// Status of the run.
    pub status: String,
    /// Change of the cost against the baseline (−0.2: a fifth less).
    pub cost_change: Option<f64>,
    /// Its deviation from the reference.
    pub deviation: Option<f64>,
}

/// The recommended settings.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct Recommended {
    /// The candidate.
    pub candidate: usize,
    /// Its overrides, `key=value`, ready for `--set`.
    pub set: Vec<String>,
    /// The part of the cost of the baseline it saves.
    pub gain: f64,
    /// Its deviation from the reference.
    pub deviation: f64,
}

/// The check on the finer mesh.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct TransferOut {
    /// The overrides of the finer mesh.
    pub set: Vec<String>,
    /// The reference run.
    pub reference: RunOut,
    /// The case as it is.
    pub baseline: RunOut,
    /// The recommended settings.
    pub recommended: RunOut,
    /// The part of the cost of the baseline the recommended settings save
    /// there.
    pub gain: Option<f64>,
    /// The share of the cost that the gain has to exceed there: `noise`,
    /// or the spread of the wall time of the case as it is over its
    /// repeats on this mesh when that is larger.
    pub noise: f64,
    /// The gain exceeds the noise and the answer is the same.
    pub holds: bool,
    /// The settings of `same_stopping` on this mesh, when there are some.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub same_stopping: Option<RunOut>,
    /// The part of the cost of the baseline they save there.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub same_stopping_gain: Option<f64>,
    /// Their gain exceeds the noise and the answer is the same.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub same_stopping_holds: Option<bool>,
}

/// What the search spent.
#[derive(Debug, Clone, Default, Serialize, JsonSchema)]
pub struct Spent {
    /// Runs started (reference, baseline, candidates, repeats, finer mesh).
    pub runs: usize,
    /// Candidates the validator refused before a run.
    pub refused: usize,
    /// Wall time of the whole search in s.
    pub seconds: f64,
}

/// Output of `study.settings`, also in `settings.json`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SettingsOutput {
    /// `foehncraft.settings-search`.
    pub format: &'static str,
    /// Version of the format.
    pub format_version: u32,
    /// The case file.
    pub case: String,
    /// The objectives, the cost first.
    pub objectives: Vec<String>,
    /// The settings searched.
    pub parameters: Vec<ParameterOut>,
    /// The quantities of the answer with their reference values.
    pub quantities: Vec<QuantityOut>,
    /// The reference run.
    pub reference: RunOut,
    /// Every candidate, the baseline first.
    pub candidates: Vec<Candidate>,
    /// The candidates on the Pareto front, cheapest first.
    pub front: Vec<usize>,
    /// The deviation up to which a candidate has the same answer.
    pub threshold: f64,
    /// The share of the cost that a gain has to exceed: `noise`, or the
    /// spread of the wall time of the case as it is over its repeats when
    /// that is larger.
    pub noise: f64,
    /// The fastest candidate with the same answer, when it beats the
    /// baseline by more than the noise.
    pub recommended: Option<Recommended>,
    /// When the recommended settings loosen `solver.tolerance`: the
    /// fastest candidate with the same answer that keeps the stopping
    /// test of the case, when it beats the baseline by more than the
    /// noise. The gain without stopping earlier.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub same_stopping: Option<Recommended>,
    /// The effect of every setting changed alone.
    pub effects: Vec<Effect>,
    /// The check on the finer mesh.
    pub transfer: Option<TransferOut>,
    /// `defaults-stay` (nothing beats the case as it is),
    /// `faster-settings` (found, not checked on a finer mesh),
    /// `confirmed`, `weaker-on-finer-mesh` (same answer, but the gain
    /// falls below `min_gain` there) or `not-confirmed` (by the finer
    /// mesh), `stopped`.
    pub verdict: String,
    /// The gain reached `min_gain`, on the finer mesh too when it was run.
    pub passed: bool,
    /// What to know before using the result.
    pub limitations: Vec<String>,
    /// What the search spent.
    pub spent: Spent,
    /// The files written: `settings.json`, `settings.md`, `front.csv`,
    /// `front.svg`.
    pub files: Vec<PathBuf>,
    /// Stopped on request.
    #[serde(skip)]
    pub stopped: bool,
}

/// `study.settings`.
pub struct Settings;

fn input_error(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::TOOL_SETTINGS, msg))
}

fn out_dir(a: &SettingsInput) -> PathBuf {
    a.out
        .clone()
        .unwrap_or_else(|| "output/settings-search".into())
}

/// A value as `--set` takes it (TOML).
fn toml_text(v: &Value) -> Result<String> {
    Ok(match v {
        Value::Bool(b) => b.to_string(),
        Value::Number(n) => n.to_string(),
        // a JSON string is a TOML basic string
        Value::String(_) => v.to_string(),
        Value::Array(a) => format!(
            "[{}]",
            a.iter()
                .map(toml_text)
                .collect::<Result<Vec<_>>>()?
                .join(", ")
        ),
        _ => return Err(input_error(format!("a setting cannot take the value {v}"))),
    })
}

fn toml_to_json(v: &toml::Value) -> Value {
    match v {
        toml::Value::String(s) => Value::String(s.clone()),
        toml::Value::Integer(i) => serde_json::json!(i),
        toml::Value::Float(f) => serde_json::json!(f),
        toml::Value::Boolean(b) => Value::Bool(*b),
        toml::Value::Array(a) => Value::Array(a.iter().map(toml_to_json).collect()),
        other => Value::String(other.to_string()),
    }
}

fn lookup<'a>(t: &'a toml::Value, key: &str) -> Option<&'a toml::Value> {
    key.split('.').try_fold(t, |v, k| v.get(k))
}

/// Two values of a setting are the same (numbers to round-off).
fn same_value(a: &Value, b: &Value) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => (x - y).abs() <= 1e-12 * x.abs().max(y.abs()),
        _ => a == b,
    }
}

/// A parameter with its levels; `None` is the value the solver chooses
/// when the case does not set the key.
struct Levels {
    key: String,
    values: Vec<Option<Value>>,
    baseline: usize,
}

impl Levels {
    fn text(&self, level: usize) -> String {
        match &self.values[level] {
            None => "default".into(),
            Some(v) => toml_text(v).unwrap_or_else(|_| v.to_string()),
        }
    }
}

/// The usual settings of a case, by its algorithm.
/// A value without the tail of a product in binary: `1e-5`, not
/// `9.999999999999999e-6`.
fn round(x: f64) -> f64 {
    format!("{x:.12e}").parse().unwrap_or(x)
}

fn preset(resolved: &toml::Value) -> Vec<Parameter> {
    let p = |key: &str, values: Value| Parameter {
        key: key.into(),
        values: values.as_array().cloned().unwrap_or_default(),
    };
    let transient = resolved.get("time").is_some();
    let coupled =
        lookup(resolved, "solver.algorithm").and_then(toml::Value::as_str) == Some("coupled");
    let turbulent = lookup(resolved, "turbulence.model")
        .and_then(toml::Value::as_str)
        .is_some_and(|m| m != "none" && m != "laminar");
    let energy = resolved.get("energy").is_some();
    let tol = lookup(resolved, "solver.tolerance")
        .and_then(toml::Value::as_float)
        .unwrap_or(1e-8);
    let mut v = Vec::new();
    if transient {
        v.push(p("solver.correctors", serde_json::json!([2, 3])));
        v.push(p(
            "solver.pressure.tolerance",
            serde_json::json!([1e-4, 1e-6, 1e-8]),
        ));
        v.push(p(
            "solver.momentum.tolerance",
            serde_json::json!([1e-4, 1e-6, 1e-8]),
        ));
        v.push(p("solver.amg_rebuild", serde_json::json!([5, 10, 50])));
        return v;
    }
    v.push(p(
        "solver.tolerance",
        serde_json::json!([tol, round(10.0 * tol), round(100.0 * tol)]),
    ));
    if coupled {
        v.push(p(
            "solver.pseudo_time.factor",
            serde_json::json!([0.5, 1.0, 2.0, 4.0]),
        ));
        v.push(p(
            "solver.coupled.tolerance",
            serde_json::json!([0.03, 0.1, 0.3]),
        ));
        v.push(p(
            "solver.coupled.pressure_tolerance",
            serde_json::json!([0.1, 0.3, 0.5]),
        ));
        v.push(p(
            "solver.coupled.momentum_reuse",
            serde_json::json!([0.0, 0.02, 0.1]),
        ));
        v.push(p(
            "solver.coupled.pressure_reuse",
            serde_json::json!([0.02, 0.05, 0.2]),
        ));
        if turbulent {
            v.push(p(
                "solver.pseudo_time.turbulence",
                serde_json::json!([0.25, 0.5, 1.0]),
            ));
        }
    } else {
        v.push(p(
            "solver.momentum.relaxation",
            serde_json::json!([0.6, 0.8, 0.9]),
        ));
        v.push(p(
            "solver.momentum.tolerance",
            serde_json::json!([1e-1, 1e-3]),
        ));
        v.push(p(
            "solver.pressure.tolerance",
            serde_json::json!([1e-1, 1e-3]),
        ));
        if turbulent {
            v.push(p(
                "solver.turbulence.relaxation",
                serde_json::json!([0.7, 0.9]),
            ));
        }
    }
    v.push(p("solver.amg_rebuild", serde_json::json!([5, 10, 20, 50])));
    if energy {
        v.push(p(
            "solver.energy.preconditioner",
            serde_json::json!(["jacobi", "reduction"]),
        ));
    }
    v
}

/// The levels of every parameter with the value of the case among them.
fn levels_of(params: &[Parameter], resolved: &toml::Value) -> Result<Vec<Levels>> {
    let mut out: Vec<Levels> = Vec::new();
    for p in params {
        if p.key.trim().is_empty() || p.key.contains('=') {
            return Err(input_error(format!(
                "`{}` is not a case key (dotted, without a value)",
                p.key
            )));
        }
        if out.iter().any(|l| l.key == p.key) {
            return Err(input_error(format!(
                "the setting `{}` is listed twice",
                p.key
            )));
        }
        if p.key.starts_with("run.limits") || p.key.starts_with("output.") {
            return Err(input_error(format!(
                "`{}` is not a solver setting: the search sets the limits and the output of its runs itself",
                p.key
            )));
        }
        let mut values: Vec<Option<Value>> = Vec::new();
        for v in &p.values {
            toml_text(v)?;
            if !values.iter().flatten().any(|w| same_value(w, v)) {
                values.push(Some(v.clone()));
            }
        }
        let base = lookup(resolved, &p.key).map(toml_to_json);
        let baseline = match &base {
            Some(b) => match values.iter().flatten().position(|w| same_value(w, b)) {
                Some(i) => i,
                None => {
                    // in ascending order among numbers, else first
                    let at = match b.as_f64() {
                        Some(x) => values
                            .iter()
                            .position(|w| w.as_ref().and_then(Value::as_f64).is_some_and(|y| y > x))
                            .unwrap_or(values.len()),
                        None => 0,
                    };
                    values.insert(at, Some(b.clone()));
                    at
                }
            },
            None => {
                values.insert(0, None);
                0
            }
        };
        if values.len() < 2 {
            return Err(input_error(format!(
                "the setting `{}` has no value besides the one of the case",
                p.key
            )));
        }
        out.push(Levels {
            key: p.key.clone(),
            values,
            baseline,
        });
    }
    if out.is_empty() {
        return Err(input_error("the search has no setting to change"));
    }
    Ok(out)
}

/// The overrides of a design against the baseline.
fn overrides(levels: &[Levels], design: &[usize]) -> Vec<String> {
    levels
        .iter()
        .zip(design)
        .filter(|(l, d)| **d != l.baseline)
        .filter_map(|(l, &d)| {
            l.values[d]
                .as_ref()
                .map(|_| format!("{}={}", l.key, l.text(d)))
        })
        .collect()
}

/// A quantity smaller than this part of the largest of its group is
/// measured against that part: a force component that is zero but for
/// round-off has no relative deviation of its own.
const SMALL: f64 = 0.01;

/// A scale below this is round-off in any unit of practice.
const NOISE: f64 = 1e-30;

/// A number of the answer.
#[derive(Debug, Clone)]
struct Quantity {
    name: String,
    group: String,
    /// The group has an arbitrary zero (a pressure, a temperature): its
    /// scale is the spread of its values, not their size.
    level: bool,
    value: f64,
    /// A scale of the group below this is zero but for round-off: for the
    /// boundary pressures a small part of the largest stress on a boundary
    /// (force by area), 0 elsewhere.
    floor: f64,
}

/// Pressures that differ by less than this part of the largest stress on
/// a boundary are one pressure: plane Couette flow has no pressure field
/// to compare, only round-off.
const NO_PRESSURE: f64 = 1e-8;

/// The numbers of a solve that may count as its answer.
fn quantities(solve: &Value) -> Vec<Quantity> {
    let mut q = Vec::new();
    // the largest stress on a boundary that carries a load
    let stress = solve["boundaries"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|b| !b["kind"].as_str().unwrap_or("").contains("symmetry"))
        .filter_map(|b| {
            let area = b["area"].as_f64().filter(|a| *a > 0.0)?;
            let f = b["force"].as_array()?;
            let size = f
                .iter()
                .filter_map(Value::as_f64)
                .fold(0.0f64, |m, x| m.hypot(x));
            Some(size / area)
        })
        .fold(0.0f64, f64::max);
    let mut push = |name: String, group: &str, level: bool, v: &Value| {
        if let Some(x) = v.as_f64().filter(|x| x.is_finite()) {
            q.push(Quantity {
                name,
                floor: if group == "pressure" {
                    NO_PRESSURE * stress
                } else {
                    0.0
                },
                group: group.to_owned(),
                level,
                value: x,
            });
        }
    };
    for m in solve["monitors"].as_array().into_iter().flatten() {
        if let Some(n) = m["name"].as_str() {
            let unit = m["unit"].as_str().unwrap_or("-");
            let level = matches!(unit, "K" | "Pa");
            push(
                format!("monitor.{n}"),
                &format!("monitors in {unit}"),
                level,
                &m["value"],
            );
        }
    }
    for b in solve["boundaries"].as_array().into_iter().flatten() {
        let Some(n) = b["name"].as_str() else {
            continue;
        };
        push(
            format!("boundary.{n}.mean_pressure"),
            "pressure",
            true,
            &b["mean_pressure"],
        );
        let kind = b["kind"].as_str().unwrap_or("");
        // nothing flows through a wall or a symmetry plane but round-off
        if !(kind.contains("wall") || kind.contains("symmetry")) {
            push(
                format!("boundary.{n}.mass_flow"),
                "mass flow",
                false,
                &b["mass_flow"],
            );
        }
        // the pressure on a symmetry plane is no load of the case
        if kind.contains("symmetry") {
            continue;
        }
        for (i, axis) in ["x", "y", "z"].iter().enumerate() {
            push(
                format!("boundary.{n}.force.{axis}"),
                "force",
                false,
                &b["force"][i],
            );
        }
    }
    push(
        "kinetic_energy".into(),
        "kinetic energy",
        false,
        &solve["balance"]["last"]["kinetic_energy"]["energy"],
    );
    for s in solve["scalars"].as_array().into_iter().flatten() {
        let Some(n) = s["name"].as_str() else {
            continue;
        };
        push(format!("scalar.{n}.min"), n, true, &s["min"]);
        push(format!("scalar.{n}.max"), n, true, &s["max"]);
        for b in s["boundaries"].as_array().into_iter().flatten() {
            let Some(bn) = b["boundary"].as_str() else {
                continue;
            };
            push(format!("scalar.{n}.{bn}.mean"), n, true, &b["mean"]);
            push(
                format!("scalar.{n}.{bn}.heat_flow"),
                &format!("{n} flow"),
                false,
                &b["heat_flow"],
            );
        }
    }
    for p in solve["wall_probes"].as_array().into_iter().flatten() {
        if let Some(n) = p["name"].as_str() {
            push(
                format!("wall_probe.{n}.skin_friction"),
                "skin friction",
                false,
                &p["skin_friction"],
            );
        }
    }
    if let Some(c) = solve["coefficients"].as_object() {
        for (k, v) in c {
            push(
                format!("coefficient.{k}"),
                &format!("coefficient {k}"),
                false,
                v,
            );
        }
    }
    q
}

/// The answer of the search: the chosen quantities of the reference run
/// with the scale of each.
fn answer(reference: &[Quantity], choice: &[MonitorChoice]) -> Result<Vec<QuantityOut>> {
    let has_monitors = reference.iter().any(|q| q.name.starts_with("monitor."));
    let chosen: Vec<(&Quantity, Option<f64>)> = if choice.is_empty() {
        reference
            .iter()
            .filter(|q| !has_monitors || q.name.starts_with("monitor."))
            .map(|q| (q, None))
            .collect()
    } else {
        let mut v: Vec<(&Quantity, Option<f64>)> = Vec::new();
        for c in choice {
            let found: Vec<&Quantity> = match c.name.strip_suffix('*') {
                Some(prefix) => reference
                    .iter()
                    .filter(|q| q.name.starts_with(prefix))
                    .collect(),
                None => reference.iter().filter(|q| q.name == c.name).collect(),
            };
            if found.is_empty() {
                let names: Vec<&str> = reference.iter().map(|q| q.name.as_str()).collect();
                return Err(input_error(format!(
                    "the run has no quantity `{}` (it has: {})",
                    c.name,
                    names.join(", ")
                )));
            }
            for q in found {
                if !v.iter().any(|(w, _)| w.name == q.name) {
                    v.push((q, c.scale));
                }
            }
        }
        v
    };
    if chosen.is_empty() {
        return Err(input_error(
            "the run has no quantity to judge the answer by: give the case a `[[monitor]]`",
        ));
    }
    let scale_of = |q: &Quantity| -> f64 {
        let group: Vec<f64> = reference
            .iter()
            .filter(|w| w.group == q.group)
            .map(|w| w.value)
            .collect();
        let (lo, hi) = group
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| {
                (l.min(x), h.max(x))
            });
        let size = group.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        let spread = hi - lo;
        let s = if q.level && spread > 0.0 {
            spread
        } else {
            q.value.abs().max(SMALL * size)
        };
        if s > 0.0 { s } else { 1.0 }
    };
    let answer: Vec<QuantityOut> = chosen
        .into_iter()
        .filter_map(|(q, scale)| {
            let given = scale.filter(|s| *s > 0.0);
            let scale = given.unwrap_or_else(|| scale_of(q));
            // a whole group at round-off (10⁻³⁰ in any unit of practice,
            // or pressures that are one pressure) has no deviation to
            // measure, unless the input gives its scale
            (given.is_some() || (scale >= NOISE && scale >= q.floor)).then(|| QuantityOut {
                name: q.name.clone(),
                group: q.group.clone(),
                reference: q.value,
                scale,
            })
        })
        .collect();
    if answer.is_empty() {
        return Err(input_error(
            "every quantity of the answer is zero but for round-off: give the case a `[[monitor]]`",
        ));
    }
    Ok(answer)
}

/// Largest deviation of a run from the answer and the quantity it is in.
fn deviation(answer: &[QuantityOut], run: &[Quantity]) -> Option<(f64, String)> {
    let mut worst: Option<(f64, String)> = None;
    for a in answer {
        let v = run.iter().find(|q| q.name == a.name)?.value;
        let d = (v - a.reference).abs() / a.scale;
        if worst.as_ref().is_none_or(|(w, _)| d > *w) {
            worst = Some((d, a.name.clone()));
        }
    }
    worst
}

/// What a run of the search gave.
struct Measured {
    out: RunOut,
    quantities: Vec<Quantity>,
    /// A study budget is spent or the person asked to stop: no more runs.
    halt: bool,
}

/// Sums of the rows of a run record: wall time, outer iterations of a
/// transient run, iterations of the linear solvers.
fn record_sums(dir: &Path) -> (Option<f64>, Option<u64>, u64) {
    let Ok(text) = std::fs::read_to_string(dir.join("run.jsonl")) else {
        return (None, None, 0);
    };
    let (mut seconds, mut outer, mut linear) = (None, None, 0u64);
    for v in text
        .lines()
        .filter_map(|l| serde_json::from_str::<Value>(l).ok())
    {
        match v["type"].as_str() {
            Some("timings") => seconds = v["seconds"].as_f64(),
            Some(t @ ("iteration" | "step")) => {
                if t == "step" {
                    outer = Some(outer.unwrap_or(0) + v["outer"].as_u64().unwrap_or(1));
                }
                linear += v["cg"].as_u64().unwrap_or(0) + v["krylov"].as_u64().unwrap_or(0);
                linear += v["bicgstab"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(Value::as_u64)
                    .sum::<u64>();
            }
            _ => {}
        }
    }
    (seconds, outer, linear)
}

/// The state of a search while it runs.
struct Search<'a, 'c> {
    a: &'a SettingsInput,
    ctx: &'a mut Ctx<'c>,
    out: PathBuf,
    spent: Spent,
    t0: std::time::Instant,
}

impl Search<'_, '_> {
    fn input(&self, set: &[String], dir: &Path) -> FlowInput {
        let mut all = self.a.set.clone();
        all.extend_from_slice(set);
        if let Some(h) = self.a.cell_hours {
            all.push(format!("run.limits.study_cell_hours={h}"));
        }
        FlowInput {
            case: self.a.case.clone(),
            set: all,
            out: Some(dir.to_path_buf()),
            threads: self.a.threads,
            no_vtkhdf: true,
            ..Default::default()
        }
    }

    /// Reads a candidate as a case, without a run: the validator.
    fn validate(&self, set: &[String], dir: &Path) -> Result<()> {
        self.input(set, dir).load(self.ctx).map(|_| ())
    }

    /// One run in `<out>/runs/<name>`.
    fn run(&mut self, name: &str, set: &[String]) -> Measured {
        let dir = self.out.join("runs").join(name);
        let mut out = RunOut {
            status: "failed".into(),
            seconds: None,
            iterations: None,
            linear_iterations: None,
            cells: None,
            deviation: None,
            worst: None,
            note: None,
            checks: None,
            warnings: Vec::new(),
            dir: Some(dir.clone()),
        };
        let input = self.input(set, &dir);
        let case = match input.load(self.ctx) {
            Ok(c) => c,
            Err(e) => {
                let d = diag::of_error(&e);
                out.status = "invalid".into();
                out.note = Some(format!("{}: {}", d.code, d.message));
                out.dir = None;
                self.spent.refused += 1;
                return Measured {
                    out,
                    quantities: Vec::new(),
                    halt: false,
                };
            }
        };
        let opts = RunOptions {
            interrupts: self.ctx.interrupts.clone(),
            build: self.ctx.build.clone(),
            roots: self.ctx.roots.clone(),
            observer: None,
            call: None,
            control: false,
            comm: None,
        };
        // a run directory of an earlier search would mix its record in
        let _ = std::fs::remove_dir_all(&dir);
        self.spent.runs += 1;
        let t = std::time::Instant::now();
        let res = engine::run(&case, name, &dir, &opts, |_| {});
        let wall = t.elapsed().as_secs_f64();
        let mut quantities = Vec::new();
        let halt;
        match res {
            Err(e) => {
                let d = diag::of_error(&e);
                halt = d.code == diag::RUN_STUDY_SPENT;
                out.note = Some(format!("{}: {}", d.code, d.message));
            }
            Ok(o) => {
                let s = &o.summary;
                let (seconds, outer, linear) = record_sums(&dir);
                out.seconds = Some(seconds.unwrap_or(wall));
                out.linear_iterations = Some(linear);
                let last = s.solves.last();
                out.cells = last.and_then(|l| l["cells"].as_u64());
                out.iterations = outer.or_else(|| last.and_then(|l| l["iterations"].as_u64()));
                let converged = last.is_some_and(|l| l["converged"].as_bool() != Some(false));
                let code = |c: &str| s.diagnostics.iter().any(|d| d.code == c);
                halt = code(diag::RUN_STUDY_BUDGET)
                    || code(diag::RUN_STUDY_SPENT)
                    || code(diag::RUN_STOP_FILE)
                    || code(diag::RUN_SIGNAL);
                match s.status {
                    Status::Stopped => {
                        out.status = "capped".into();
                        out.note = s
                            .diagnostics
                            .iter()
                            .find(|d| d.code.starts_with("RUN"))
                            .map(|d| format!("{}: {}", d.code, d.message));
                    }
                    Status::Error => {
                        out.note = s
                            .diagnostics
                            .first()
                            .map(|d| format!("{}: {}", d.code, d.message));
                    }
                    Status::Finished | Status::FailedChecks if !converged => {
                        out.status = "not-converged".into();
                    }
                    Status::Finished | Status::FailedChecks => {
                        out.status = "ok".into();
                        for d in &s.diagnostics {
                            if d.severity == diag::Severity::Warning
                                && !out.warnings.iter().any(|w| w == d.code)
                            {
                                out.warnings.push(d.code.to_owned());
                            }
                        }
                        if s.status == Status::FailedChecks {
                            out.checks = Some(
                                s.diagnostics
                                    .iter()
                                    .find(|d| d.severity == diag::Severity::Error)
                                    .map_or("a check of the case fails".to_owned(), |d| {
                                        format!("{}: {}", d.code, d.message)
                                    }),
                            );
                        }
                        if let Some(l) = last {
                            quantities = quantities_of(l);
                        }
                    }
                }
            }
        }
        Measured {
            out,
            quantities,
            halt,
        }
    }

    fn over_time(&self) -> bool {
        self.a
            .max_wall_time
            .is_some_and(|m| self.t0.elapsed().as_secs_f64() >= m)
    }
}

fn quantities_of(solve: &Value) -> Vec<Quantity> {
    quantities(solve)
}

fn cost_of(o: Objective, r: &RunOut) -> Option<f64> {
    match o {
        Objective::WallTime => r.seconds,
        Objective::Iterations => r.iterations.map(|i| i as f64),
        Objective::LinearIterations => r.linear_iterations.map(|i| i as f64),
        Objective::Deviation => r.deviation,
    }
}

/// The spread of repeated wall times as a share of their median: 0 for
/// fewer than two.
fn spread(times: &[f64]) -> f64 {
    match median(times.to_vec()) {
        Some(m) if times.len() > 1 && m > 0.0 => {
            let (lo, hi) = times.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), &t| {
                (lo.min(t), hi.max(t))
            });
            (hi - lo) / m
        }
        _ => 0.0,
    }
}

fn median(mut v: Vec<f64>) -> Option<f64> {
    v.sort_by(f64::total_cmp);
    match v.len() {
        0 => None,
        n if n % 2 == 1 => Some(v[n / 2]),
        n => Some(0.5 * (v[n / 2 - 1] + v[n / 2])),
    }
}

/// The objective vectors of the candidates that ran to the end; a
/// deviation below a hundredth of the bar counts as that hundredth, so
/// that round-off does not make a front.
fn points(cands: &[Candidate], objectives: &[Objective], threshold: f64) -> Vec<(usize, Vec<f64>)> {
    cands
        .iter()
        .filter(|c| c.run.status == "ok")
        .filter_map(|c| {
            let p: Option<Vec<f64>> = objectives
                .iter()
                .map(|&o| {
                    cost_of(o, &c.run).map(|x| {
                        if o == Objective::Deviation {
                            x.max(0.01 * threshold)
                        } else {
                            x
                        }
                    })
                })
                .collect();
            p.map(|p| (c.id, p))
        })
        .collect()
}

fn rank_all(cands: &mut [Candidate], objectives: &[Objective], threshold: f64) -> Vec<usize> {
    let pts = points(cands, objectives, threshold);
    let vectors: Vec<Vec<f64>> = pts.iter().map(|(_, p)| p.clone()).collect();
    let ranks = pareto::ranks(&vectors);
    for c in cands.iter_mut() {
        c.rank = None;
    }
    for ((id, _), r) in pts.iter().zip(&ranks) {
        cands[*id].rank = Some(*r);
    }
    // of candidates with the same objectives the first one stands for all
    let mut front: Vec<usize> = Vec::new();
    for i in pareto::front(&vectors) {
        if !front.iter().any(|&j| vectors[j] == vectors[i]) {
            front.push(i);
        }
    }
    front.into_iter().map(|i| pts[i].0).collect()
}

impl Tool for Settings {
    const ID: &'static str = "study.settings";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Search the solver settings of a flow case (D566): candidates over case keys run against a tight reference, the Pareto front of cost against deviation, the effect of every setting, the fastest settings with the same answer and their check on a finer mesh; needs a budget of evaluations.";
    const CATEGORY: Category = Category::Study;
    const ACTION: Action = Action::StartRun;
    type Input = SettingsInput;
    type Output = SettingsOutput;

    /// The output directory, the estimate of one run of the case and its
    /// limits.
    fn effects(a: &SettingsInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let out = out_dir(a);
        let input = FlowInput {
            case: a.case.clone(),
            set: a.set.clone(),
            threads: a.threads,
            ..Default::default()
        };
        let case = input.load(ctx)?;
        let estimate = engine::estimate(&case, &out.join("runs").join("c000"), &ctx.build)?;
        Ok(Effects {
            writes: vec![out],
            estimate: Some(estimate),
            limits: Some(case.run.limits),
            publishes: false,
        })
    }

    fn call(a: SettingsInput, ctx: &mut Ctx<'_>) -> Result<SettingsOutput> {
        search(&a, ctx)
    }

    fn exit_code(o: &SettingsOutput) -> i32 {
        if o.stopped { 3 } else { 0 }
    }
}

#[allow(clippy::too_many_lines)]
fn search(a: &SettingsInput, ctx: &mut Ctx<'_>) -> Result<SettingsOutput> {
    let Some(budget) = a.evaluations.filter(|n| *n > 0) else {
        return Err(input_error(
            "a settings search needs a budget: `evaluations`, the number of candidate runs",
        ));
    };
    let mut objectives = if a.objectives.is_empty() {
        vec![Objective::WallTime, Objective::Deviation]
    } else {
        a.objectives.clone()
    };
    objectives.dedup();
    let Some(&cost) = objectives.iter().find(|o| **o != Objective::Deviation) else {
        return Err(input_error(
            "the objectives need a cost: `wall-time`, `iterations` or `linear-iterations`",
        ));
    };
    let accept = a.accept.unwrap_or(1e-3);
    let cap = a.cap.unwrap_or(1.5);
    let mut noise = a.noise.unwrap_or(if cost == Objective::WallTime {
        0.05
    } else {
        0.0
    });
    // what the input asks for; `noise` grows to the spread of the baseline
    let noise_given = noise;
    let min_gain = a.min_gain.unwrap_or(0.2);
    if !(accept > 0.0 && cap >= 1.0 && noise >= 0.0) {
        return Err(input_error(
            "`accept` must be positive, `cap` at least 1 and `noise` not negative",
        ));
    }
    let out = out_dir(a);
    ctx.roots.check_write(&out)?;
    let base_input = FlowInput {
        case: a.case.clone(),
        set: a.set.clone(),
        threads: a.threads,
        ..Default::default()
    };
    let base_case = base_input.load(ctx)?;
    let resolved: toml::Value =
        toml::from_str(&base_case.resolved_toml()?).context("the resolved case is not TOML")?;
    let transient = resolved.get("time").is_some();
    let params = if a.parameters.is_empty() {
        preset(&resolved)
    } else {
        a.parameters.clone()
    };
    let levels = levels_of(&params, &resolved)?;
    let sizes: Vec<usize> = levels.iter().map(|l| l.values.len()).collect();
    let base_design: Vec<usize> = levels.iter().map(|l| l.baseline).collect();
    std::fs::create_dir_all(&out)?;
    let mut s = Search {
        a,
        ctx,
        out: out.clone(),
        spent: Spent::default(),
        t0: std::time::Instant::now(),
    };
    let mut limitations: Vec<String> = Vec::new();

    // every setting must be a key the case takes, before anything runs
    for (p, l) in levels.iter().enumerate() {
        for d in 0..l.values.len() {
            let mut design = base_design.clone();
            design[p] = d;
            let set = overrides(&levels, &design);
            if let Err(e) = s.validate(&set, &out.join("runs").join("check")) {
                let dg = diag::of_error(&e);
                if dg.code == diag::CASE_UNKNOWN_KEY || dg.code == diag::CASE_SET {
                    return Err(input_error(format!(
                        "the setting `{}` = {}: {}",
                        l.key,
                        l.text(d),
                        dg.message
                    )));
                }
            }
        }
    }

    // the reference: tight tolerances
    let reference_set: Vec<String> = if !a.reference.is_empty() {
        a.reference.clone()
    } else if transient {
        let correctors = lookup(&resolved, "solver.correctors")
            .and_then(toml::Value::as_integer)
            .unwrap_or(2);
        vec![
            "solver.momentum.tolerance=1e-10".into(),
            "solver.pressure.tolerance=1e-10".into(),
            format!("solver.correctors={}", correctors + 1),
        ]
    } else {
        let tol = lookup(&resolved, "solver.tolerance")
            .and_then(toml::Value::as_float)
            .unwrap_or(1e-8);
        let iterations = lookup(&resolved, "solver.max_iterations")
            .and_then(toml::Value::as_integer)
            .unwrap_or(2000);
        vec![
            format!("solver.tolerance={:e}", (tol * 1e-2).max(1e-13)),
            format!("solver.max_iterations={}", 3 * iterations),
        ]
    };
    s.ctx.line(&format!(
        "settings search of {}: {} settings, {} candidates at most",
        a.case.display(),
        levels.len(),
        budget
    ));
    s.ctx.line("reference run (tight tolerances) ...");
    let reference = s.run("reference", &reference_set);
    let mut stopped = reference.halt;
    if reference.out.status == "invalid" || reference.out.status == "failed" {
        return Err(input_error(format!(
            "the reference run did not run: {}",
            reference.out.note.clone().unwrap_or_default()
        )));
    }
    let reference_quantities = if reference.quantities.is_empty() {
        // not converged to the tight tolerance: its values still serve
        let dir = out.join("runs").join("reference");
        let r = engine::read_result(&dir)?;
        limitations.push(format!(
            "the reference run ended as `{}`: deviations near its own residual level are not resolved",
            reference.out.status
        ));
        r["solves"]
            .as_array()
            .and_then(|v| v.last())
            .map(quantities)
            .unwrap_or_default()
    } else {
        reference.quantities.clone()
    };
    let answer = answer(&reference_quantities, &a.monitors)?;

    // the baseline
    let mut cands: Vec<Candidate> = Vec::new();
    let mut seen: BTreeSet<levels::Design> = BTreeSet::new();
    let judge = |m: &mut Measured| {
        if m.out.status == "ok" {
            match deviation(&answer, &m.quantities) {
                Some((d, w)) => {
                    m.out.deviation = Some(d);
                    m.out.worst = Some(w);
                }
                None => {
                    m.out.status = "failed".into();
                    m.out.note = Some("the run lacks a quantity of the answer".into());
                }
            }
        }
    };
    s.ctx.line("baseline (the case as it is) ...");
    let mut base = s.run("c000", &[]);
    judge(&mut base);
    stopped |= base.halt;
    if base.out.status != "ok" {
        return Err(input_error(format!(
            "the case as it is ended as `{}`{}: a search needs a baseline that runs to its end",
            base.out.status,
            base.out
                .note
                .as_ref()
                .map_or(String::new(), |n| format!(" ({n})"))
        )));
    }
    let base_cost = cost_of(cost, &base.out).unwrap_or(0.0);
    let base_deviation = base.out.deviation.unwrap_or(0.0);
    let threshold = accept.max(1.05 * base_deviation);
    let base_checks = base.out.checks.is_some();
    let base_warnings = base.out.warnings.clone();
    if let Some(c) = &base.out.checks {
        limitations.push(format!(
            "the case as it is fails a check of its own ({c}): candidates are not judged by the checks of the case"
        ));
    }
    if base_deviation > accept {
        limitations.push(format!(
            "the case as it is deviates from the reference by {base_deviation:.2e}, more than `accept` = {accept:.1e}: its own deviation is the bar"
        ));
    }
    seen.insert(base_design.clone());
    cands.push(Candidate {
        id: 0,
        origin: "baseline".into(),
        design: base_design.clone(),
        set: Vec::new(),
        run: base.out,
        rank: None,
    });
    // the limits of a candidate: the cap on its cost
    let limit_set: Vec<String> = match cost {
        Objective::WallTime => vec![format!(
            "run.limits.max_wall_time={:.3}",
            (cap * base_cost).max(1.0)
        )],
        Objective::Iterations if !transient => vec![format!(
            "run.limits.max_iterations={}",
            (cap * base_cost).ceil() as u64
        )],
        _ => Vec::new(),
    };
    let line = |c: &Candidate| -> String {
        let mut l = format!("  c{:03} {:<13}", c.id, c.run.status);
        if let Some(t) = c.run.seconds {
            let _ = write!(l, " {t:8.2} s");
        }
        if let Some(i) = c.run.iterations {
            let _ = write!(l, " {i:6} it");
        }
        if let Some(d) = c.run.deviation {
            let _ = write!(l, "  dev {d:.1e}");
        }
        let _ = write!(
            l,
            "  {}",
            if c.set.is_empty() {
                "(the case as it is)".to_owned()
            } else {
                c.set.join(" ")
            }
        );
        l
    };
    s.ctx.line(&line(&cands[0]));

    // evaluates designs until the budget ends; true when the search goes on
    let mut evaluated = 0usize;
    let mut evaluate = |s: &mut Search<'_, '_>,
                        cands: &mut Vec<Candidate>,
                        designs: Vec<levels::Design>,
                        origin: &str,
                        stopped: &mut bool|
     -> bool {
        for design in designs {
            if evaluated >= budget || *stopped {
                return false;
            }
            if s.over_time() {
                return false;
            }
            let id = cands.len();
            let set = overrides(&levels, &design);
            let mut run_set = set.clone();
            run_set.extend(limit_set.iter().cloned());
            let mut m = s.run(&format!("c{id:03}"), &run_set);
            judge(&mut m);
            if m.out.status == "ok" && m.out.checks.is_some() && !base_checks {
                m.out.status = "failed-checks".into();
                m.out.note = m.out.checks.clone();
            }
            if m.out.status == "ok"
                && let Some(w) = m.out.warnings.iter().find(|w| !base_warnings.contains(w))
            {
                m.out.status = "new-warning".into();
                m.out.note = Some(format!(
                    "{w}: a warning that the case as it is does not have (see `result.json` of the run)"
                ));
            }
            *stopped |= m.halt;
            if m.out.status != "invalid" {
                evaluated += 1;
            }
            let c = Candidate {
                id,
                origin: origin.to_owned(),
                design,
                set,
                run: m.out,
                rank: None,
            };
            s.ctx.line(&line(&c));
            cands.push(c);
        }
        true
    };

    // screening: one setting at a time, nearest values first
    let mut screen = levels::screening(&base_design, &sizes);
    // a level `default` that is not the baseline cannot be set
    screen.retain(|d| {
        d.iter()
            .zip(&levels)
            .all(|(&l, lv)| l == lv.baseline || lv.values[l].is_some())
    });
    // half of the budget at most, so that combinations get their share
    let share = if screen.len() > budget.div_ceil(2) && budget > 2 {
        budget.div_ceil(2)
    } else {
        screen.len()
    };
    screen.truncate(share);
    for d in &screen {
        seen.insert(d.clone());
    }
    let n_screen = screen.len();
    let mut go = evaluate(&mut s, &mut cands, screen, "screening", &mut stopped);
    let screened = cands.len();

    // the best single changes together
    if go {
        let mut combined = base_design.clone();
        for (p, lv) in levels.iter().enumerate() {
            let best = cands[1..screened]
                .iter()
                .filter(|c| c.design[p] != lv.baseline && c.run.status == "ok")
                .filter(|c| c.run.deviation.is_some_and(|d| d <= threshold))
                .filter_map(|c| cost_of(cost, &c.run).map(|x| (x, c.design[p])))
                .filter(|(x, _)| *x < (1.0 - noise) * base_cost)
                .min_by(|a, b| a.0.total_cmp(&b.0));
            if let Some((_, l)) = best {
                combined[p] = l;
            }
        }
        if seen.insert(combined.clone()) {
            go = evaluate(&mut s, &mut cands, vec![combined], "combined", &mut stopped);
        }
    }

    // generations
    let population = a.population.unwrap_or(8).max(1);
    let seed = a.seed.unwrap_or(1);
    let mut counter = 0u64;
    let mut uniform = || {
        counter += 1;
        rng::uniform_keyed([rng::stream::SETTINGS_SEARCH, seed, counter, 0])
    };
    let mut generation = 0;
    while go {
        generation += 1;
        rank_all(&mut cands, &objectives, threshold);
        let pts = points(&cands, &objectives, threshold);
        let vectors: Vec<Vec<f64>> = pts.iter().map(|(_, p)| p.clone()).collect();
        let ranks = pareto::ranks(&vectors);
        let crowd = pareto::crowding(&vectors, &ranks);
        let behind = ranks.iter().copied().max().unwrap_or(0) + 1;
        let members: Vec<levels::Member> = cands
            .iter()
            .filter(|c| c.run.status != "invalid")
            .map(|c| match pts.iter().position(|(id, _)| *id == c.id) {
                Some(i) => levels::Member {
                    design: c.design.clone(),
                    rank: ranks[i],
                    crowding: crowd[i],
                },
                None => levels::Member {
                    design: c.design.clone(),
                    rank: behind,
                    crowding: 0.0,
                },
            })
            .collect();
        let mut kids = levels::offspring(&members, &sizes, population, &mut seen, &mut uniform);
        kids.retain(|d| {
            d.iter()
                .zip(&levels)
                .all(|(&l, lv)| l == lv.baseline || lv.values[l].is_some())
        });
        if kids.is_empty() {
            break;
        }
        go = evaluate(
            &mut s,
            &mut cands,
            kids,
            &format!("generation {generation}"),
            &mut stopped,
        );
    }

    // wall times again for the baseline and the front
    let repeats = a.repeats.unwrap_or(1).max(1);
    let mut front = rank_all(&mut cands, &objectives, threshold);
    if repeats > 1 && !stopped {
        let mut again: Vec<usize> = vec![0];
        again.extend(front.iter().copied().filter(|&i| i != 0));
        // round by round, so that a machine that drifts over minutes
        // slows every candidate of a round alike
        let mut times: Vec<Vec<f64>> = again
            .iter()
            .map(|&id| cands[id].run.seconds.into_iter().collect())
            .collect();
        s.ctx.line(&format!(
            "wall times again: {} candidates, {} more round(s) ...",
            again.len(),
            repeats - 1
        ));
        for r in 1..repeats {
            for (k, &id) in again.iter().enumerate() {
                let mut set = cands[id].set.clone();
                if id != 0 {
                    set.extend(limit_set.iter().cloned());
                }
                let m = s.run(&format!("c{id:03}-r{r}"), &set);
                stopped |= m.halt;
                if m.out.status == "ok" {
                    times[k].extend(m.out.seconds);
                }
            }
        }
        // the spread of the baseline over the rounds is the noise of this
        // machine: a gain has to be larger
        if cost == Objective::WallTime {
            noise = noise.max(spread(&times[0]));
        }
        for (k, &id) in again.iter().enumerate() {
            cands[id].run.seconds = median(std::mem::take(&mut times[k]));
        }
        front = rank_all(&mut cands, &objectives, threshold);
    }
    let base_cost = cost_of(cost, &cands[0].run).unwrap_or(base_cost);

    // the fastest candidate with the same answer
    let stops_earlier = stops_earlier_set;
    let fastest = |same_stopping: bool| -> Option<Recommended> {
        cands
            .iter()
            .filter(|c| c.run.status == "ok" && c.run.deviation.is_some_and(|d| d <= threshold))
            .filter(|c| !(same_stopping && stops_earlier(&c.set)))
            .filter_map(|c| cost_of(cost, &c.run).map(|x| (x, c.id)))
            .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
            .filter(|(x, id)| *id != 0 && *x < (1.0 - noise) * base_cost && base_cost > 0.0)
            .map(|(x, id)| Recommended {
                candidate: id,
                set: cands[id].set.clone(),
                gain: 1.0 - x / base_cost,
                deviation: cands[id].run.deviation.unwrap_or(0.0),
            })
    };
    let recommended = fastest(false);
    let same_stopping = recommended
        .as_ref()
        .filter(|r| stops_earlier(&r.set))
        .and_then(|_| fastest(true));

    // the effect of every setting alone
    let effects: Vec<Effect> = cands[1..screened.min(cands.len())]
        .iter()
        .filter_map(|c| {
            let p = c
                .design
                .iter()
                .zip(&base_design)
                .position(|(a, b)| a != b)?;
            Some(Effect {
                key: levels[p].key.clone(),
                value: levels[p].text(c.design[p]),
                candidate: c.id,
                status: c.run.status.clone(),
                cost_change: cost_of(cost, &c.run)
                    .filter(|_| c.run.status == "ok" && base_cost > 0.0)
                    .map(|x| x / base_cost - 1.0),
                deviation: c.run.deviation,
            })
        })
        .collect();

    // the finer mesh
    let mut transfer = None;
    if let (Some(rec), false, false) = (&recommended, a.transfer.is_empty(), stopped) {
        s.ctx
            .line("finer mesh: reference, the case as it is, recommended ...");
        let with = |extra: &[String]| -> Vec<String> {
            let mut v = a.transfer.clone();
            v.extend_from_slice(extra);
            v
        };
        let r = s.run("t-reference", &with(&reference_set));
        let fine_answer = if r.quantities.is_empty() {
            None
        } else {
            answer_like(&answer, &r.quantities)
        };
        let mut b = s.run("t-baseline", &with(&[]));
        let mut c = s.run("t-recommended", &with(&rec.set));
        // and the fastest settings that keep the stopping test of the case
        let mut k = same_stopping
            .as_ref()
            .map(|k| s.run("t-same-stopping", &with(&k.set)));
        stopped |= r.halt || b.halt || c.halt || k.as_ref().is_some_and(|k| k.halt);
        let mut tk: Vec<f64> = k.iter().filter_map(|k| k.out.seconds).collect();
        // more rounds for the wall time, the two in turn
        let (mut tb, mut tc): (Vec<f64>, Vec<f64>) = (
            b.out.seconds.into_iter().collect(),
            c.out.seconds.into_iter().collect(),
        );
        for round in 1..repeats {
            if stopped || b.out.status != "ok" || c.out.status != "ok" {
                break;
            }
            let b2 = s.run(&format!("t-baseline-r{round}"), &with(&[]));
            let c2 = s.run(&format!("t-recommended-r{round}"), &with(&rec.set));
            stopped |= b2.halt || c2.halt;
            if b2.out.status == "ok" {
                tb.extend(b2.out.seconds);
            }
            if c2.out.status == "ok" {
                tc.extend(c2.out.seconds);
            }
            if let (Some(ks), Some(k0)) = (&same_stopping, &k)
                && k0.out.status == "ok"
            {
                let k2 = s.run(&format!("t-same-stopping-r{round}"), &with(&ks.set));
                stopped |= k2.halt;
                if k2.out.status == "ok" {
                    tk.extend(k2.out.seconds);
                }
            }
        }
        // the noise of the finer mesh is measured there
        let fine_noise = if cost == Objective::WallTime {
            noise_given.max(spread(&tb))
        } else {
            noise_given
        };
        b.out.seconds = median(tb).or(b.out.seconds);
        c.out.seconds = median(tc).or(c.out.seconds);
        if let Some(k) = &mut k {
            k.out.seconds = median(tk).or(k.out.seconds);
        }
        if let Some(fa) = &fine_answer {
            for m in [Some(&mut b), Some(&mut c), k.as_mut()]
                .into_iter()
                .flatten()
            {
                if m.out.status == "ok"
                    && let Some((d, w)) = deviation(fa, &m.quantities)
                {
                    m.out.deviation = Some(d);
                    m.out.worst = Some(w);
                }
            }
        }
        let gain = match (cost_of(cost, &b.out), cost_of(cost, &c.out)) {
            (Some(x), Some(y)) if x > 0.0 && c.out.status == "ok" && b.out.status == "ok" => {
                Some(1.0 - y / x)
            }
            _ => None,
        };
        // the case as it is has to hold on the finer mesh before anything
        // can be confirmed there
        let fine_deviation = b.out.deviation.unwrap_or(f64::INFINITY);
        let sound = b.out.status == "ok" && fine_deviation <= threshold;
        if !sound && !stopped {
            limitations.push(match (&b.out.deviation, b.out.status.as_str()) {
                (Some(d), "ok") => format!(
                    "on the finer mesh the case as it is deviates from its tight reference by {d:.1e} ({}), above the bar of {threshold:.1e}: its own settings do not hold there (time step, corrections or tolerances), so nothing is confirmed on that mesh",
                    b.out.worst.as_deref().unwrap_or("-")
                ),
                _ => format!(
                    "on the finer mesh the case as it is ends as `{}`: nothing is confirmed on that mesh",
                    b.out.status
                ),
            });
        }
        let checks = (c.out.checks.is_none() || b.out.checks.is_some())
            && c.out.warnings.iter().all(|w| b.out.warnings.contains(w));
        if sound && !checks && !stopped {
            limitations.push(
                "on the finer mesh the recommended settings fail a check or raise a warning that the case as it is does not"
                    .into(),
            );
        }
        let holds = sound
            && checks
            && gain.is_some_and(|g| g > fine_noise)
            && c.out.deviation.is_some_and(|d| d <= threshold);
        let same_stopping_gain =
            k.as_ref()
                .and_then(|k| match (cost_of(cost, &b.out), cost_of(cost, &k.out)) {
                    (Some(x), Some(y))
                        if x > 0.0 && k.out.status == "ok" && b.out.status == "ok" =>
                    {
                        Some(1.0 - y / x)
                    }
                    _ => None,
                });
        let same_stopping_holds = k.as_ref().map(|k| {
            sound
                && (k.out.checks.is_none() || b.out.checks.is_some())
                && k.out.warnings.iter().all(|w| b.out.warnings.contains(w))
                && same_stopping_gain.is_some_and(|g| g > fine_noise)
                && k.out.deviation.is_some_and(|d| d <= threshold)
        });
        if holds
            && let (Some(g), Some(r)) = (gain, &recommended)
            && g < min_gain
            && r.gain >= min_gain
        {
            limitations.push(format!(
                "the gain shrinks on the finer mesh: {:.0} % there, {:.0} % on the mesh of the search",
                100.0 * g,
                100.0 * r.gain
            ));
        }
        transfer = Some(TransferOut {
            set: a.transfer.clone(),
            reference: r.out,
            baseline: b.out,
            recommended: c.out,
            gain,
            noise: fine_noise,
            holds,
            same_stopping: k.map(|k| k.out),
            same_stopping_gain,
            same_stopping_holds,
        });
    }

    // the verdict
    let verdict = if stopped {
        "stopped"
    } else {
        match (&recommended, &transfer) {
            (None, _) => "defaults-stay",
            (Some(_), None) => "faster-settings",
            (Some(r), Some(t)) if t.holds => {
                // a gain that falls below `min_gain` on the finer mesh is
                // not the gain of the search
                if r.gain >= min_gain && t.gain.is_some_and(|g| g < min_gain) {
                    "weaker-on-finer-mesh"
                } else {
                    "confirmed"
                }
            }
            (Some(_), Some(_)) => "not-confirmed",
        }
    };
    let passed = recommended.as_ref().is_some_and(|r| r.gain >= min_gain)
        && transfer
            .as_ref()
            .is_none_or(|t| t.holds && t.gain.is_some_and(|g| g >= min_gain));
    if cost == Objective::WallTime {
        limitations.push(format!(
            "wall times are those of this machine while the search ran ({} run(s) per candidate); a gain below {:.0} % does not count",
            repeats,
            100.0 * noise
        ));
    }
    if let Some(r) = &recommended
        && let Some(t) = r.set.iter().find(|x| x.starts_with("solver.tolerance="))
    {
        limitations.push(format!(
            "the recommended settings stop the run earlier (`{t}`): part of the gain is bought with the deviation of {:.1e}; {}",
            r.deviation,
            match &same_stopping {
                Some(k) => format!(
                    "with the stopping test of the case the gain is {:.0} % (candidate {})",
                    100.0 * k.gain,
                    k.candidate
                ),
                None => "with the stopping test of the case no candidate beats the case as it is by more than the noise".to_owned(),
            }
        ));
    }
    if recommended.is_some() && transfer.is_none() && !stopped {
        limitations.push(
            "the gain is measured on one mesh only: `transfer` checks it on a finer one".into(),
        );
    }
    if n_screen > screened.saturating_sub(1)
        || share < levels::screening(&base_design, &sizes).len()
    {
        limitations.push(
            "the budget did not cover every single change: the table of effects is incomplete"
                .into(),
        );
    }
    let failed = cands
        .iter()
        .filter(|c| matches!(c.run.status.as_str(), "failed" | "not-converged"))
        .count();
    if failed > 0 {
        limitations.push(format!(
            "{failed} candidate(s) failed or did not converge: these settings are not safe for this case"
        ));
    }
    s.spent.seconds = s.t0.elapsed().as_secs_f64();
    let files = vec![
        out.join("settings.json"),
        out.join("settings.md"),
        out.join("front.csv"),
        out.join("front.svg"),
    ];
    let result = SettingsOutput {
        format: FORMAT,
        format_version: FORMAT_VERSION,
        case: a.case.display().to_string(),
        objectives: objectives.iter().map(|o| o.name().to_owned()).collect(),
        parameters: levels
            .iter()
            .map(|l| ParameterOut {
                key: l.key.clone(),
                values: (0..l.values.len()).map(|i| l.text(i)).collect(),
                baseline: l.baseline,
            })
            .collect(),
        quantities: answer,
        reference: reference.out,
        candidates: cands,
        front,
        threshold,
        noise,
        recommended,
        same_stopping,
        effects,
        transfer,
        verdict: verdict.into(),
        passed,
        limitations,
        spent: s.spent.clone(),
        files,
        stopped,
    };
    let _ = std::fs::remove_dir_all(out.join("runs").join("check"));
    std::fs::write(
        out.join("settings.json"),
        serde_json::to_string_pretty(&result)? + "\n",
    )?;
    std::fs::write(out.join("settings.md"), report(&result, cost))?;
    std::fs::write(out.join("front.csv"), front_csv(&result))?;
    std::fs::write(out.join("front.svg"), front_svg(&result, cost))?;
    for l in summary_lines(&result, cost) {
        s.ctx.line(&l);
    }
    Ok(result)
}

/// The answer of the coarse search on another mesh: the same quantities
/// with the reference values and scales of that mesh.
fn answer_like(answer: &[QuantityOut], reference: &[Quantity]) -> Option<Vec<QuantityOut>> {
    let choice: Vec<MonitorChoice> = answer
        .iter()
        .map(|q| MonitorChoice {
            name: q.name.clone(),
            scale: None,
        })
        .collect();
    self::answer(reference, &choice).ok()
}

fn stops_earlier_set(set: &[String]) -> bool {
    set.iter().any(|x| x.starts_with("solver.tolerance="))
}

fn cost_label(cost: Objective) -> &'static str {
    match cost {
        Objective::WallTime => "wall time (s)",
        Objective::Iterations => "outer iterations",
        Objective::LinearIterations => "linear iterations",
        Objective::Deviation => "deviation",
    }
}

fn fmt_cost(cost: Objective, r: &RunOut) -> String {
    match (cost, cost_of(cost, r)) {
        (_, None) => "–".into(),
        (Objective::WallTime, Some(x)) => format!("{x:.2}"),
        (_, Some(x)) => format!("{x:.0}"),
    }
}

fn fmt_seconds(r: &RunOut) -> String {
    r.seconds.map_or("–".into(), |t| format!("{t:.2}"))
}

fn summary_lines(o: &SettingsOutput, cost: Objective) -> Vec<String> {
    let mut v = Vec::new();
    let base = &o.candidates[0].run;
    v.push(format!(
        "front: {} of {} candidates; the case as it is: {} {}, deviation {:.1e}",
        o.front.len(),
        o.candidates.len(),
        fmt_cost(cost, base),
        cost_label(cost),
        base.deviation.unwrap_or(0.0)
    ));
    match &o.recommended {
        Some(r) => {
            v.push(format!(
                "recommended: c{:03}, {:.0} % less {} at deviation {:.1e}",
                r.candidate,
                100.0 * r.gain,
                cost_label(cost),
                r.deviation
            ));
            v.push(format!("  --set {}", r.set.join(" --set ")));
            if stops_earlier_set(&r.set) {
                match &o.same_stopping {
                    Some(k) => {
                        v.push(format!(
                            "with the stopping test of the case: c{:03}, {:.0} % less at deviation {:.1e}",
                            k.candidate,
                            100.0 * k.gain,
                            k.deviation
                        ));
                        v.push(format!("  --set {}", k.set.join(" --set ")));
                    }
                    None => v.push(
                        "with the stopping test of the case: nothing beats the case as it is"
                            .into(),
                    ),
                }
            }
        }
        None => v.push(
            "no candidate with the same answer beats the case as it is: the defaults stay".into(),
        ),
    }
    if let Some(t) = &o.transfer {
        v.push(format!(
            "finer mesh ({} cells): {} against {} {}, gain {}: {}",
            t.baseline.cells.unwrap_or(0),
            fmt_cost(cost, &t.recommended),
            fmt_cost(cost, &t.baseline),
            cost_label(cost),
            t.gain.map_or("–".into(), |g| format!("{:.0} %", 100.0 * g)),
            if t.holds { "holds" } else { "does not hold" }
        ));
        if let (Some(k), Some(g), Some(h)) = (
            &t.same_stopping,
            t.same_stopping_gain,
            t.same_stopping_holds,
        ) {
            v.push(format!(
                "  with the stopping test of the case: {} {}, gain {:.0} %: {}",
                fmt_cost(cost, k),
                cost_label(cost),
                100.0 * g,
                if h { "holds" } else { "does not hold" }
            ));
        }
    }
    v.push(format!(
        "verdict: {}{}; {} runs in {:.0} s; wrote {}",
        o.verdict,
        if o.passed { " (passed)" } else { "" },
        o.spent.runs,
        o.spent.seconds,
        o.files[1].display()
    ));
    v
}

fn report(o: &SettingsOutput, cost: Objective) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "# Settings search of `{}`\n", o.case);
    let base = &o.candidates[0].run;
    let _ = writeln!(
        s,
        "Verdict: **{}**{}. Objectives: {}. {} runs, {:.0} s.\n",
        o.verdict,
        if o.passed {
            " (the asked gain is reached)"
        } else {
            ""
        },
        o.objectives.join(", "),
        o.spent.runs,
        o.spent.seconds
    );
    match &o.recommended {
        Some(r) => {
            let c = &o.candidates[r.candidate].run;
            let _ = writeln!(
                s,
                "Recommended: candidate {} with {} {} against {} of the case as it is ({:.0} % less), deviation from the reference {:.1e} (bar {:.1e}).\n\n```sh\nfoehn flow {} --set {}\n```\n",
                r.candidate,
                fmt_cost(cost, c),
                cost_label(cost),
                fmt_cost(cost, base),
                100.0 * r.gain,
                r.deviation,
                o.threshold,
                o.case,
                r.set
                    .iter()
                    .map(|x| format!("'{x}'"))
                    .collect::<Vec<_>>()
                    .join(" --set ")
            );
            if stops_earlier_set(&r.set) {
                match &o.same_stopping {
                    Some(k) => {
                        let _ = writeln!(
                            s,
                            "These settings stop the run earlier. With the stopping test of the case: candidate {} with {} {} ({:.0} % less), deviation {:.1e}.\n\n```sh\nfoehn flow {} --set {}\n```\n",
                            k.candidate,
                            fmt_cost(cost, &o.candidates[k.candidate].run),
                            cost_label(cost),
                            100.0 * k.gain,
                            k.deviation,
                            o.case,
                            k.set
                                .iter()
                                .map(|x| format!("'{x}'"))
                                .collect::<Vec<_>>()
                                .join(" --set ")
                        );
                    }
                    None => {
                        let _ = writeln!(
                            s,
                            "These settings stop the run earlier. With the stopping test of the case, no candidate is cheaper than the case as it is by more than the noise.\n"
                        );
                    }
                }
            }
        }
        None => {
            let _ = writeln!(
                s,
                "No candidate with the same answer (deviation up to {:.1e}) is cheaper than the case as it is by more than the noise: the settings of the case stay.\n",
                o.threshold
            );
        }
    }
    if let Some(t) = &o.transfer {
        let _ = writeln!(
            s,
            "## Finer mesh\n\nOverrides: `{}`.\n\n| run | status | cells | wall time (s) | iterations | deviation |\n|---|---|---|---|---|---|",
            t.set.join("`, `")
        );
        let mut rows = vec![
            ("reference", &t.reference),
            ("the case as it is", &t.baseline),
            ("recommended", &t.recommended),
        ];
        if let Some(k) = &t.same_stopping {
            rows.push(("with the stopping test of the case", k));
        }
        for (n, r) in rows {
            let _ = writeln!(
                s,
                "| {n} | {} | {} | {} | {} | {} |",
                r.status,
                r.cells.map_or("–".into(), |c| c.to_string()),
                fmt_seconds(r),
                r.iterations.map_or("–".into(), |c| c.to_string()),
                r.deviation.map_or("–".into(), |d| format!("{d:.1e}")),
            );
        }
        let _ = writeln!(
            s,
            "\nGain on the finer mesh: {} (it has to exceed {:.0} %). The gain {}.\n",
            t.gain
                .map_or("not measured".into(), |g| format!("{:.0} %", 100.0 * g)),
            100.0 * t.noise,
            if t.holds { "holds" } else { "does not hold" }
        );
        if let (Some(g), Some(h)) = (t.same_stopping_gain, t.same_stopping_holds) {
            let _ = writeln!(
                s,
                "With the stopping test of the case: {:.0} %. The gain {}.\n",
                100.0 * g,
                if h { "holds" } else { "does not hold" }
            );
        }
    }
    let _ = writeln!(
        s,
        "## Pareto front\n\n![front](front.svg)\n\n| candidate | wall time (s) | iterations | deviation | worst quantity | settings |\n|---|---|---|---|---|---|"
    );
    for &id in &o.front {
        let c = &o.candidates[id];
        let _ = writeln!(
            s,
            "| {} | {} | {} | {:.1e} | {} | {} |",
            id,
            fmt_seconds(&c.run),
            c.run.iterations.map_or("–".into(), |i| i.to_string()),
            c.run.deviation.unwrap_or(0.0),
            c.run.worst.as_deref().unwrap_or("–"),
            if c.set.is_empty() {
                "the case as it is".into()
            } else {
                format!("`{}`", c.set.join("` `"))
            }
        );
    }
    let _ = writeln!(
        s,
        "\n## Effect of one setting alone\n\nChange of the cost against the case as it is ({} {}).\n\n| setting | value | status | cost | deviation |\n|---|---|---|---|---|",
        fmt_cost(cost, base),
        cost_label(cost)
    );
    for e in &o.effects {
        let _ = writeln!(
            s,
            "| `{}` | {} | {} | {} | {} |",
            e.key,
            e.value,
            e.status,
            e.cost_change
                .map_or("–".into(), |c| format!("{:+.0} %", 100.0 * c)),
            e.deviation.map_or("–".into(), |d| format!("{d:.1e}")),
        );
    }
    let _ = writeln!(
        s,
        "\n## Settings searched\n\n| setting | values (the case's own in bold) |\n|---|---|"
    );
    for p in &o.parameters {
        let vals: Vec<String> = p
            .values
            .iter()
            .enumerate()
            .map(|(i, v)| {
                if i == p.baseline {
                    format!("**{v}**")
                } else {
                    v.clone()
                }
            })
            .collect();
        let _ = writeln!(s, "| `{}` | {} |", p.key, vals.join(", "));
    }
    let _ = writeln!(
        s,
        "\n## The answer\n\nReference run: {}, {} iterations, {} s. A deviation is the largest of |value − reference| / scale over these quantities.\n\n| quantity | group | reference | scale |\n|---|---|---|---|",
        o.reference.status,
        o.reference.iterations.map_or("–".into(), |i| i.to_string()),
        o.reference
            .seconds
            .map_or("–".into(), |t| format!("{t:.2}")),
    );
    for q in &o.quantities {
        let _ = writeln!(
            s,
            "| `{}` | {} | {:.6e} | {:.3e} |",
            q.name, q.group, q.reference, q.scale
        );
    }
    let _ = writeln!(
        s,
        "\n## All candidates\n\n| candidate | origin | status | wall time (s) | iterations | linear iterations | deviation | rank | settings |\n|---|---|---|---|---|---|---|---|---|"
    );
    for c in &o.candidates {
        let _ = writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            c.id,
            c.origin,
            c.run.status,
            fmt_seconds(&c.run),
            c.run.iterations.map_or("–".into(), |i| i.to_string()),
            c.run
                .linear_iterations
                .map_or("–".into(), |i| i.to_string()),
            c.run.deviation.map_or("–".into(), |d| format!("{d:.1e}")),
            c.rank.map_or("–".into(), |r| r.to_string()),
            if c.set.is_empty() {
                "–".into()
            } else {
                format!("`{}`", c.set.join("` `"))
            }
        );
    }
    if !o.limitations.is_empty() {
        let _ = writeln!(s, "\n## Limitations\n");
        for l in &o.limitations {
            let _ = writeln!(s, "- {l}");
        }
    }
    s
}

fn front_csv(o: &SettingsOutput) -> String {
    let mut s = String::from(
        "candidate,origin,status,seconds,iterations,linear_iterations,deviation,rank,on_front,settings\n",
    );
    let num = |x: Option<f64>| x.map_or(String::new(), |v| format!("{v:e}"));
    let int = |x: Option<u64>| x.map_or(String::new(), |v| v.to_string());
    for c in &o.candidates {
        let _ = writeln!(
            s,
            "{},{},{},{},{},{},{},{},{},\"{}\"",
            c.id,
            c.origin,
            c.run.status,
            num(c.run.seconds),
            int(c.run.iterations),
            int(c.run.linear_iterations),
            num(c.run.deviation),
            c.rank.map_or(String::new(), |r| r.to_string()),
            u8::from(o.front.contains(&c.id)),
            c.set.join(" ")
        );
    }
    s
}

fn front_svg(o: &SettingsOutput, cost: Objective) -> String {
    let floor = 0.01 * o.threshold;
    let pt = |c: &Candidate| -> Option<(f64, f64)> {
        Some((cost_of(cost, &c.run)?, c.run.deviation?.max(floor)))
    };
    let ok: Vec<&Candidate> = o
        .candidates
        .iter()
        .filter(|c| c.run.status == "ok")
        .collect();
    let all: Vec<(f64, f64)> = ok.iter().filter_map(|c| pt(c)).collect();
    let front: Vec<(f64, f64)> = o
        .front
        .iter()
        .filter_map(|&i| pt(&o.candidates[i]))
        .collect();
    let base: Vec<(f64, f64)> = pt(&o.candidates[0]).into_iter().collect();
    let rec: Vec<(f64, f64)> = o
        .recommended
        .as_ref()
        .and_then(|r| pt(&o.candidates[r.candidate]))
        .into_iter()
        .collect();
    let (lo, hi) = all.iter().fold((f64::INFINITY, 0.0f64), |(l, h), p| {
        (l.min(p.0), h.max(p.0))
    });
    let bar = [(lo, o.threshold), (hi, o.threshold)];
    let mut series = vec![
        plot::Series {
            label: "candidates",
            points: &all,
            markers: true,
        },
        plot::Series {
            label: "the case as it is",
            points: &base,
            markers: true,
        },
        plot::Series {
            label: "Pareto front",
            points: &front,
            markers: false,
        },
        plot::Series {
            label: "same answer below",
            points: &bar,
            markers: false,
        },
    ];
    if !rec.is_empty() {
        series.push(plot::Series {
            label: "recommended",
            points: &rec,
            markers: true,
        });
    }
    plot::chart(
        "Settings search: cost against deviation from the reference",
        cost_label(cost),
        "deviation",
        &series,
        false,
        true,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_as_overrides() {
        assert_eq!(toml_text(&serde_json::json!(0.7)).unwrap(), "0.7");
        assert_eq!(toml_text(&serde_json::json!("amg")).unwrap(), "\"amg\"");
        assert_eq!(toml_text(&serde_json::json!(true)).unwrap(), "true");
        assert_eq!(toml_text(&serde_json::json!([1, 2])).unwrap(), "[1, 2]");
        assert!(toml_text(&serde_json::json!({"a": 1})).is_err());
    }

    #[test]
    fn levels_take_in_the_value_of_the_case() {
        let resolved: toml::Value =
            toml::from_str("[solver]\namg_rebuild = 10\nalgorithm = \"simplec\"\n").unwrap();
        let params = vec![
            Parameter {
                key: "solver.amg_rebuild".into(),
                values: vec![serde_json::json!(5), serde_json::json!(20)],
            },
            Parameter {
                key: "solver.momentum.relaxation".into(),
                values: vec![serde_json::json!(0.8), serde_json::json!(0.9)],
            },
            Parameter {
                key: "solver.algorithm".into(),
                values: vec![serde_json::json!("simplec"), serde_json::json!("coupled")],
            },
        ];
        let l = levels_of(&params, &resolved).unwrap();
        // 10 goes between 5 and 20
        assert_eq!(l[0].baseline, 1);
        assert_eq!(l[0].text(1), "10");
        // not in the resolved case: the solver's default is level 0
        assert_eq!(l[1].baseline, 0);
        assert_eq!(l[1].text(0), "default");
        assert_eq!(l[2].baseline, 0);
        assert_eq!(l[2].values.len(), 2);
        assert_eq!(
            overrides(&l, &[2, 1, 1]),
            vec![
                "solver.amg_rebuild=20",
                "solver.momentum.relaxation=0.8",
                "solver.algorithm=\"coupled\""
            ]
        );
        assert!(overrides(&l, &[1, 0, 0]).is_empty());
    }

    #[test]
    fn bad_parameters_are_refused() {
        let resolved: toml::Value = toml::from_str("[solver]\n").unwrap();
        let p = |key: &str, values: Vec<Value>| Parameter {
            key: key.into(),
            values,
        };
        for bad in [
            vec![p("solver.a=1", vec![serde_json::json!(1)])],
            vec![p("run.limits.max_wall_time", vec![serde_json::json!(1)])],
            vec![
                p("solver.a", vec![serde_json::json!(1)]),
                p("solver.a", vec![serde_json::json!(2)]),
            ],
            vec![],
        ] {
            let e = levels_of(&bad, &resolved).err().unwrap();
            assert_eq!(diag::of_error(&e).code, diag::TOOL_SETTINGS);
        }
    }

    #[test]
    fn deviation_uses_the_scale_of_the_group() {
        let solve = |p_in: f64, p_out: f64, fx: f64, fz: f64| {
            serde_json::json!({
                "boundaries": [
                    {"name": "in", "kind": "velocity-inlet", "mean_pressure": p_in, "mass_flow": -1.0, "force": [fx, 0.0, fz]},
                    {"name": "out", "kind": "static-pressure-outlet", "mean_pressure": p_out, "mass_flow": 1.0, "force": [0.0, 0.0, 0.0]},
                    {"name": "side", "kind": "wall", "mean_pressure": p_out, "mass_flow": 1e-35, "force": [0.0, 0.0, 0.0]},
                    {"name": "front", "kind": "symmetry", "mean_pressure": p_out, "mass_flow": 0.0, "force": [0.0, 0.0, 50.0]},
                ],
            })
        };
        // absolute pressures: the scale is the pressure drop of 100 Pa
        let reference = quantities(&solve(100_100.0, 100_000.0, 2.0, 1e-18));
        let ans = answer(&reference, &[]).unwrap();
        let p = ans
            .iter()
            .find(|q| q.name == "boundary.in.mean_pressure")
            .unwrap();
        assert!((p.scale - 100.0).abs() < 1e-9);
        // nothing of a wall's mass flow or a symmetry plane's force
        assert!(!ans.iter().any(|q| q.name == "boundary.side.mass_flow"));
        assert!(
            !ans.iter()
                .any(|q| q.name.starts_with("boundary.front.force"))
        );
        assert!(ans.iter().any(|q| q.name == "boundary.out.mass_flow"));
        // 1 Pa off is 1 % of the drop; the noise force z does not count
        let run = quantities(&solve(100_101.0, 100_000.0, 2.0, 3e-18));
        let (d, worst) = deviation(&ans, &run).unwrap();
        assert!((d - 0.01).abs() < 1e-9, "{d}");
        assert_eq!(worst, "boundary.in.mean_pressure");
        // a chosen quantity with its own scale
        let ans = answer(
            &reference,
            &[MonitorChoice {
                name: "boundary.in.force.*".into(),
                scale: Some(4.0),
            }],
        )
        .unwrap();
        assert_eq!(ans.len(), 3);
        let run = quantities(&solve(0.0, 0.0, 2.4, 0.0));
        assert!((deviation(&ans, &run).unwrap().0 - 0.1).abs() < 1e-9);
        // an unknown name lists what there is
        let e = answer(
            &reference,
            &[MonitorChoice {
                name: "monitor.torque".into(),
                scale: None,
            }],
        )
        .err()
        .unwrap();
        assert!(format!("{e:#}").contains("boundary.in.mass_flow"));
    }

    #[test]
    fn pressures_that_are_one_pressure_are_not_compared() {
        // plane Couette flow: the walls carry a shear force, the pressure
        // is zero but for round-off
        let solve = |p: f64| {
            serde_json::json!({
                "boundaries": [
                    {"name": "in", "kind": "velocity-inlet", "area": 0.1, "mean_pressure": p, "mass_flow": -0.05, "force": [-0.1 * p, 0.0, 0.0]},
                    {"name": "out", "kind": "static-pressure-outlet", "area": 0.1, "mean_pressure": 0.0, "mass_flow": 0.05, "force": [0.0, 0.0, 0.0]},
                    {"name": "top", "kind": "wall", "area": 1.0, "mean_pressure": 0.8 * p, "mass_flow": 0.0, "force": [-0.02, 0.0, 0.0]},
                ],
            })
        };
        let ans = answer(&quantities(&solve(5e-13)), &[]).unwrap();
        assert!(!ans.iter().any(|q| q.group == "pressure"), "{ans:?}");
        // another round-off pressure changes nothing
        let (d, _) = deviation(&ans, &quantities(&solve(4e-11))).unwrap();
        assert!(d < 1e-6, "{d}");
        // with a pressure drop of the size of the wall stress they count
        let ans = answer(&quantities(&solve(0.01)), &[]).unwrap();
        assert_eq!(ans.iter().filter(|q| q.group == "pressure").count(), 3);
        // and a chosen scale keeps them in any case
        let ans = answer(
            &quantities(&solve(5e-13)),
            &[MonitorChoice {
                name: "boundary.top.mean_pressure".into(),
                scale: Some(1.0),
            }],
        )
        .unwrap();
        assert_eq!(ans.len(), 1);
    }

    #[test]
    fn user_monitors_are_the_answer_when_the_case_has_them() {
        let solve = serde_json::json!({
            "monitors": [{"name": "torque", "unit": "N m", "value": 2.0}],
            "boundaries": [{"name": "in", "mean_pressure": 1.0, "mass_flow": 1.0, "force": [1.0, 0.0, 0.0]}],
        });
        let ans = answer(&quantities(&solve), &[]).unwrap();
        assert_eq!(ans.len(), 1);
        assert_eq!(ans[0].name, "monitor.torque");
    }

    #[test]
    fn median_of_repeats() {
        assert_eq!(median(vec![3.0, 1.0, 2.0]), Some(2.0));
        assert_eq!(median(vec![4.0, 1.0]), Some(2.5));
        assert_eq!(median(vec![]), None);
        assert_eq!(spread(&[]), 0.0);
        assert_eq!(spread(&[5.0]), 0.0);
        assert!((spread(&[9.0, 10.0, 11.0]) - 0.2).abs() < 1e-12);
    }

    #[test]
    fn the_search_files_of_the_catalogue_read() {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/tools");
        for (file, evaluations, transfer) in [
            ("settings_cavity.json", 12, false),
            ("settings_cavity_transient.toml", 30, true),
            ("settings_heated_wall.toml", 40, true),
            ("settings_backstep_coupled.toml", 40, true),
        ] {
            let a = SettingsInput::from_file(&folder.join(file))
                .unwrap_or_else(|e| panic!("{file}: {e}"));
            assert_eq!(a.evaluations, Some(evaluations), "{file}");
            assert_eq!(!a.transfer.is_empty(), transfer, "{file}");
            // the case of the search is in the catalogue
            assert!(
                Path::new(env!("CARGO_MANIFEST_DIR"))
                    .join("../..")
                    .join(&a.case)
                    .exists(),
                "{file}: {}",
                a.case.display()
            );
        }
    }

    #[test]
    fn preset_values_carry_no_binary_tail() {
        assert_eq!(round(10.0 * 1e-6).to_string(), "0.00001");
        assert_eq!(round(100.0 * 1e-6), 1e-4);
        assert_eq!(round(0.3), 0.3);
    }
}
