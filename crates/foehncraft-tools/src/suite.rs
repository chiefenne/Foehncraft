//! `bench.suite`: the benchmark suite (plan: benchmark-suite-plan, B2).
//!
//! Runs the suite cases on a ladder of mesh sizes with a fixed number of
//! iterations, checks the total kinetic energy against a reference table,
//! stops a case at the first size that does not fit in memory, and writes one
//! `bench.json` ([`foehncraft_bench::result`]) per run.

use crate::case::FlowInput;
use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::{Context, Result};
use foehncraft_bench::result::{
    BenchResult, CaseInfo, CodeInfo, FORMAT, FORMAT_VERSION, HardwareInfo, Metrics, Status,
};
use foehncraft_bench::sysinfo;
use foehncraft_flow::case::output_dir;
use foehncraft_flow::engine::{self, RunOptions};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

const GIB: f64 = 1024.0 * 1024.0 * 1024.0;

/// Default size ladder: factor 4 in cells.
pub const LADDER: [u64; 6] = [
    100_000,
    400_000,
    1_600_000,
    6_400_000,
    25_000_000,
    100_000_000,
];

/// One suite case.
struct SuiteCase {
    /// Cells per direction from the wanted count.
    mesh: fn(u64) -> [u64; 3],
    /// What the run is checked by.
    check: Check,
    /// Has `[radiation] bundles` and `interval` (the interval of the case file).
    radiation_interval: Option<u32>,
    id: &'static str,
    short: &'static str,
    file: &'static str,
    transient: bool,
    default_steps: usize,
}

/// The check quantity of a case.
#[derive(Clone, Copy, PartialEq)]
enum Check {
    /// Total kinetic energy.
    Kinetic,
    /// Norm of the first-law terms of the domain.
    FirstLaw,
    /// The radiation term of the first law: zero means no radiation ran.
    Radiation,
}

/// Concentric pipes: 4k x 52k cells in one wedge layer (208 k^2 cells; the
/// zone borders stay on cell borders).
fn pipe_cells(n: u64) -> [u64; 3] {
    let k = (((n as f64) / 208.0).sqrt().round() as u64).max(1);
    [4 * k, 52 * k, 1]
}

fn channel_cells(n: u64) -> [u64; 3] {
    // the channel box is 1 : 20 : 1 in length; cells 1 : 2 : 1
    let a = (((n as f64) / 2.0).cbrt().round() as u64).max(2);
    [a, 2 * a, a]
}

fn cavity_cells(n: u64) -> [u64; 3] {
    let a = ((n as f64).cbrt().round() as u64).max(2);
    [a, a, a]
}

const CASES: [SuiteCase; 4] = [
    SuiteCase {
        mesh: channel_cells,
        check: Check::Kinetic,
        radiation_interval: None,
        id: "steady-sst-channel",
        short: "channel",
        file: "examples/cases/bench/suite_channel_sst.toml",
        transient: false,
        default_steps: 100,
    },
    SuiteCase {
        mesh: cavity_cells,
        check: Check::Kinetic,
        radiation_interval: None,
        id: "transient-cavity",
        short: "cavity",
        file: "examples/cases/bench/suite_cavity_transient.toml",
        transient: true,
        default_steps: 20,
    },
    SuiteCase {
        mesh: pipe_cells,
        check: Check::FirstLaw,
        radiation_interval: None,
        id: "cht-concentric-pipes",
        short: "cht-pipes",
        file: "examples/cases/bench/suite_cht_pipes.toml",
        transient: false,
        default_steps: 100,
    },
    SuiteCase {
        mesh: pipe_cells,
        check: Check::Radiation,
        radiation_interval: Some(10),
        id: "cht-concentric-pipes-radiation",
        short: "cht-pipes-radiation",
        file: "examples/cases/bench/suite_cht_pipes_radiation.toml",
        transient: false,
        default_steps: 100,
    },
];

/// Input of `bench.suite`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SuiteInput {
    /// Cases: `channel`, `cavity`, `cht-pipes`, `cht-pipes-radiation`
    /// (default: all four).
    #[serde(default)]
    pub cases: Option<Vec<String>>,
    /// Approximate cell counts (default: 0.1M, 0.4M, 1.6M, 6.4M, 25M, 100M).
    #[serde(default)]
    pub sizes: Option<Vec<u64>>,
    /// Outer iterations (steady) or time steps (transient) per run
    /// (default 100 and 20).
    #[serde(default)]
    pub iterations: Option<usize>,
    /// Radiation bundles (rays) per call for the radiation case, a list for a
    /// sweep of the ray count (default 100000, the value of the case file).
    #[serde(default)]
    pub bundles: Option<Vec<u64>>,
    /// CPU threads (default: all cores).
    #[serde(default)]
    pub threads: Option<usize>,
    /// `cpu` (default) or `cuda`.
    #[serde(default)]
    pub backend: Option<String>,
    /// PTX module of the cuda backend.
    #[serde(default)]
    pub ptx: Option<PathBuf>,
    /// Memory limit in GiB for the host (default 85 % of the installed
    /// memory) and, with `cuda`, `gpu_memory_gib` for the device.
    #[serde(default)]
    pub memory_gib: Option<f64>,
    /// Device memory in GiB (cuda runs; no default: a size that does not
    /// fit shows up as a failed run).
    #[serde(default)]
    pub gpu_memory_gib: Option<f64>,
    /// GPU name to record (default: what the build reports).
    #[serde(default)]
    pub gpu_name: Option<String>,
    /// GPU memory type to record, e.g. `HBM2e` (not detectable).
    #[serde(default)]
    pub gpu_memory_type: Option<String>,
    /// Name or handle to record in the result files (optional).
    #[serde(default)]
    pub submitter: Option<String>,
    /// Directory for the result files and run output (default
    /// `output/bench-suite`).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// Reference table (default `benchmarks/references.json`, or the table
    /// built into the program when that file does not exist).
    #[serde(default)]
    pub references: Option<PathBuf>,
    /// Write the check values of this run into the reference table instead
    /// of comparing (for the reference machine).
    #[serde(default)]
    pub record_reference: bool,
    /// Relative tolerance of the check (default 1e-6).
    #[serde(default)]
    pub tolerance: Option<f64>,
}

/// One line of the output.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SuiteRun {
    /// Case id.
    pub case: String,
    /// Cells of the mesh.
    pub cells: u64,
    /// `ok`, `invalid`, `no_reference`, `out_of_memory` or `failed`.
    pub status: String,
    /// Million cell-iterations per second.
    pub mcell_iterations_per_s: Option<f64>,
    /// The `bench.json` written.
    pub file: Option<PathBuf>,
}

/// Output of `bench.suite`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SuiteOutput {
    /// Runs in order.
    pub runs: Vec<SuiteRun>,
    /// Reference table written (`record_reference`).
    pub references_written: Option<PathBuf>,
    /// Runs that were invalid or failed.
    #[serde(skip)]
    pub failures: Vec<String>,
}

/// `bench.suite`.
pub struct Suite;

type Refs = BTreeMap<String, f64>;

/// The reference table of the repository, built in so that an installed
/// program has it without the source tree.
const BUILT_IN_REFS: &str = include_str!("../../../benchmarks/references.json");

/// The reference table of a run. A missing default table falls back to the
/// built-in one; a missing table that was asked for by name is an error,
/// unless this run records it. A table that cannot be read is always an error.
fn read_refs(a: &SuiteInput) -> Result<Refs> {
    let p = refs_path(a);
    let text = match std::fs::read_to_string(&p) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            if a.record_reference {
                return Ok(Refs::new());
            }
            if a.references.is_some() {
                anyhow::bail!(
                    "reference table {} not found (record_reference writes one)",
                    p.display()
                );
            }
            BUILT_IN_REFS.to_owned()
        }
        Err(e) => return Err(e).with_context(|| format!("reference table {}", p.display())),
    };
    serde_json::from_str(&text).with_context(|| format!("reference table {}", p.display()))
}

/// Compares a check value with its reference: the status and the note.
fn judge(key: &str, value: f64, reference: Option<f64>, tol: f64) -> (Status, Option<String>) {
    let Some(rf) = reference else {
        return (
            Status::NoReference,
            Some(format!("no reference for {key}: not ranked")),
        );
    };
    let rel = (value - rf).abs() / rf.abs().max(1e-300);
    if rel <= tol {
        (Status::Ok, None)
    } else {
        (
            Status::Invalid,
            Some(format!(
                "check value {value:e} differs from the reference {rf:e} by {rel:.1e} (tolerance {tol:.1e})"
            )),
        )
    }
}

fn out_dir(a: &SuiteInput) -> PathBuf {
    a.out.clone().unwrap_or_else(|| "output/bench-suite".into())
}

fn refs_path(a: &SuiteInput) -> PathBuf {
    a.references
        .clone()
        .unwrap_or_else(|| "benchmarks/references.json".into())
}

/// Seconds per cell-iteration from the last `timings` row of a run record.
fn timings(dir: &Path) -> Option<(u64, f64)> {
    let text = std::fs::read_to_string(dir.join("run.jsonl")).ok()?;
    let v = text
        .lines()
        .rev()
        .filter_map(|l| serde_json::from_str::<serde_json::Value>(l).ok())
        .find(|v| v["type"] == "timings")?;
    let s = v["solves"].as_array()?.first()?;
    let ns = s["ns_per_cell_step"]
        .as_f64()
        .or_else(|| s["ns_per_cell_iteration"].as_f64())?;
    Some((v["cells"].as_u64()?, ns * 1e-9))
}

impl Tool for Suite {
    const ID: &'static str = "bench.suite";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Run the benchmark suite: the suite cases on a ladder of mesh sizes with a fixed iteration count, a check value against a reference, stops at the memory limit, one bench.json per run (benchmarks/README.md).";
    const CATEGORY: Category = Category::Bench;
    const ACTION: Action = Action::StartRun;
    type Input = SuiteInput;
    type Output = SuiteOutput;

    /// The output directory and, with `record_reference`, the table.
    fn effects(a: &SuiteInput, _ctx: &mut Ctx<'_>) -> Result<Effects> {
        let mut writes = vec![out_dir(a)];
        if a.record_reference {
            writes.push(refs_path(a));
        }
        Ok(Effects {
            writes,
            ..Default::default()
        })
    }

    fn call(a: SuiteInput, ctx: &mut Ctx<'_>) -> Result<SuiteOutput> {
        let out = out_dir(&a);
        ctx.roots.check_write(&out)?;
        let rpath = refs_path(&a);
        let mut refs = read_refs(&a)?;
        let tol = a.tolerance.unwrap_or(1e-6);
        let backend = a.backend.clone().unwrap_or_else(|| "cpu".into());
        let sizes = a.sizes.clone().unwrap_or_else(|| LADDER.to_vec());
        let host_limit = a
            .memory_gib
            .or_else(|| sysinfo::host_memory_gib().map(|m| 0.85 * m));
        let wanted: Vec<&SuiteCase> = match &a.cases {
            None => CASES.iter().collect(),
            Some(names) => {
                let mut v = Vec::new();
                for n in names {
                    let Some(c) = CASES.iter().find(|c| c.short == n || c.id == n) else {
                        anyhow::bail!(
                            "unknown suite case `{n}` (channel, cavity, cht-pipes, cht-pipes-radiation)"
                        );
                    };
                    v.push(c);
                }
                v
            }
        };
        let mut runs = Vec::new();
        let mut failures = Vec::new();
        for case in wanted {
            let steps = a.iterations.unwrap_or(case.default_steps);
            let bundle_list: Vec<Option<u64>> = match (case.radiation_interval, &a.bundles) {
                (Some(_), Some(b)) => b.iter().map(|&x| Some(x)).collect(),
                (Some(_), None) => vec![Some(100_000)],
                _ => vec![None],
            };
            'sizes: for &n in &sizes {
                for &bn in &bundle_list {
                    let cells = (case.mesh)(n);
                    let mut name = format!("{}-{}", case.short, cells[0] * cells[1] * cells[2]);
                    if let (Some(b), true) = (bn, bundle_list.len() > 1) {
                        name = format!("{name}-b{b}");
                    }
                    let dir = out.join(&name);
                    let mut set = vec![format!(
                        "mesh.generate.cells=[{}, {}, {}]",
                        cells[0], cells[1], cells[2]
                    )];
                    if let Some(b) = bn {
                        set.push(format!("radiation.bundles={b}"));
                    }
                    if case.transient {
                        set.push(format!("time.steps={steps}"));
                    }
                    let input = FlowInput {
                        case: PathBuf::from(case.file),
                        set,
                        out: Some(dir.clone()),
                        threads: a.threads,
                        max_iterations: (!case.transient).then_some(steps),
                        no_vtkhdf: true,
                        backend: Some(backend.clone()),
                        ptx: a.ptx.clone(),
                        ..Default::default()
                    };
                    let mut flow = input.load(ctx)?;
                    let (_, rdir) = output_dir(&flow, &input.case, input.out.clone());
                    let est = engine::estimate(&flow, &rdir, &ctx.build)?;
                    let host = est.host_memory / GIB;
                    let mut r = base_result(&a, ctx, case, &backend, steps);
                    r.case.bundles = bn;
                    r.case.radiation_interval = case.radiation_interval;
                    r.metrics.memory_estimate_gib = Some(host);
                    let too_big = host_limit.is_some_and(|l| host > l)
                        || (backend != "cpu"
                            && a.gpu_memory_gib
                                .is_some_and(|l| est.device_memory / GIB > l));
                    let mut stop = false;
                    if too_big {
                        ctx.line(&format!(
                        "{}: {} cells need about {host:.1} GiB, over the memory limit: stopping this case",
                        case.id,
                        est.cells
                    ));
                        r.case.cells = est.cells as u64;
                        r.metrics.status = Status::OutOfMemory;
                        r.metrics.note = Some(format!("estimated {host:.1} GiB host memory"));
                        stop = true;
                    } else {
                        ctx.line(&format!(
                            "{}: {} cells, {steps} iterations ...",
                            case.id, est.cells
                        ));
                        r.case.cells = est.cells as u64;
                        flow.run.threads = a.threads.or(flow.run.threads);
                        let opts = RunOptions {
                            interrupts: ctx.interrupts.clone(),
                            build: ctx.build.clone(),
                            roots: ctx.roots.clone(),
                            observer: None,
                            call: None,
                            control: false,
                            comm: None,
                        };
                        let sampler = sysinfo::RssSampler::start();
                        let res = engine::run(&flow, &name, &rdir, &opts, |l| ctx.line(l));
                        let peak = sampler.stop();
                        match res {
                            Err(e) => {
                                r.metrics.status = Status::Failed;
                                r.metrics.note = Some(format!("{e:#}"));
                                stop = true;
                            }
                            Ok(o) => {
                                let (check_name, ke) = check_value(case, &o.summary.solves);
                                let t = timings(&rdir);
                                match (ke, t) {
                                    (Some(ke), Some((c, spi))) => {
                                        r.case.cells = c;
                                        r.metrics.seconds_per_iteration = Some(spi * c as f64);
                                        r.metrics.peak_memory_gib = peak;
                                        r.metrics.check_name = Some(check_name.into());
                                        r.metrics.check_value = Some(ke);
                                        let key = match bn {
                                            Some(b) => {
                                                format!("{}/{}/{}/b{}", case.id, c, steps, b)
                                            }
                                            None => format!("{}/{}/{}", case.id, c, steps),
                                        };
                                        if a.record_reference {
                                            refs.insert(key, ke);
                                            r.metrics.check_reference = Some(ke);
                                            r.metrics.status = Status::Ok;
                                        } else {
                                            let rf = refs.get(&key).copied();
                                            r.metrics.check_reference = rf;
                                            (r.metrics.status, r.metrics.note) =
                                                judge(&key, ke, rf, tol);
                                            if let Some(n) = &r.metrics.note {
                                                ctx.line(n);
                                            }
                                        }
                                    }
                                    _ => {
                                        r.metrics.status = Status::Failed;
                                        r.metrics.note = Some(
                                            "the run wrote no timing or kinetic energy".into(),
                                        );
                                    }
                                }
                            }
                        }
                    }
                    r.derive();
                    let status = match r.metrics.status {
                        Status::Ok => "ok",
                        Status::Invalid => "invalid",
                        Status::NoReference => "no_reference",
                        Status::OutOfMemory => "out_of_memory",
                        Status::Failed => "failed",
                    }
                    .to_owned();
                    std::fs::create_dir_all(&out)?;
                    let file = out.join(format!("bench-{name}.json"));
                    let wrote = r.validate().map(|()| std::fs::write(&file, r.to_json()));
                    let file = match wrote {
                        Ok(Ok(())) => Some(file),
                        Ok(Err(e)) => anyhow::bail!("{}: {e}", file.display()),
                        Err(m) => {
                            failures.push(format!("{name}: {m}"));
                            None
                        }
                    };
                    if matches!(r.metrics.status, Status::Invalid | Status::Failed) {
                        failures.push(format!(
                            "{name}: {}",
                            r.metrics.note.clone().unwrap_or_else(|| status.clone())
                        ));
                    }
                    runs.push(SuiteRun {
                        case: case.id.into(),
                        cells: r.case.cells,
                        status,
                        mcell_iterations_per_s: r.metrics.mcell_iterations_per_s,
                        file,
                    });
                    if stop || matches!(r.metrics.status, Status::Failed) {
                        break 'sizes;
                    }
                }
            }
        }
        let references_written = if a.record_reference {
            ctx.roots.check_write(&rpath)?;
            if let Some(d) = rpath.parent() {
                std::fs::create_dir_all(d)?;
            }
            std::fs::write(&rpath, serde_json::to_string_pretty(&refs)? + "\n")?;
            Some(rpath)
        } else {
            None
        };
        Ok(SuiteOutput {
            runs,
            references_written,
            failures,
        })
    }

    fn exit_code(o: &SuiteOutput) -> i32 {
        if o.failures.is_empty() { 0 } else { 2 }
    }
}

fn base_result(
    a: &SuiteInput,
    ctx: &Ctx<'_>,
    case: &SuiteCase,
    backend: &str,
    steps: usize,
) -> BenchResult {
    let b = &ctx.build;
    let gpu = (backend != "cpu").then(|| {
        a.gpu_name
            .clone()
            .or_else(|| b.gpu.clone())
            .unwrap_or_else(|| "unknown GPU".into())
    });
    BenchResult {
        format: FORMAT.into(),
        format_version: FORMAT_VERSION,
        date_utc: foehncraft_bench::report::today_utc(),
        submitter: a.submitter.clone(),
        code: CodeInfo {
            version: env!("CARGO_PKG_VERSION").into(),
            commit: b.commit.clone(),
            features: b.features.clone(),
        },
        hardware: HardwareInfo {
            platform: b.platform.clone(),
            os_version: None,
            // (the Python module's build info names no CPU)
            cpu: if b.cpu.trim().is_empty() {
                sysinfo::cpu_model()
            } else {
                b.cpu.clone()
            },
            cpu_cores: sysinfo::cpu_cores(),
            memory_gib: sysinfo::host_memory_gib(),
            gpu,
            gpu_memory_gib: a.gpu_memory_gib,
            gpu_memory_type: a.gpu_memory_type.clone(),
        },
        case: CaseInfo {
            id: case.id.into(),
            cells: 0,
            backend: if backend == "cpu" { "cpu" } else { "gpu" }.into(),
            threads: a
                .threads
                .map_or_else(|| sysinfo::cpu_cores().unwrap_or(1), |t| t as u32),
            ranks: 1,
            iterations: steps as u32,
            bundles: None,
            radiation_interval: None,
        },
        metrics: Metrics {
            status: Status::Failed,
            seconds_per_iteration: None,
            mcell_iterations_per_s: None,
            peak_memory_gib: None,
            memory_estimate_gib: None,
            joules_per_iteration: None,
            check_name: None,
            check_value: None,
            check_reference: None,
            note: None,
        },
    }
}

/// The check quantity of a run, name and value: the total kinetic energy; for
/// the thermal cases the root of the sum of squares of the first-law terms of
/// the domain (heat in and out, sources, radiation, storage); for the
/// radiation case the radiation term alone (thermal radiation absorbed less
/// emitted in the volume), which is exactly zero when no radiation ran.
fn check_value(case: &SuiteCase, solves: &[serde_json::Value]) -> (&'static str, Option<f64>) {
    let Some(s) = solves.first() else {
        return ("kinetic_energy", None);
    };
    let f = &s["balance"]["first_law"][0];
    match case.check {
        Check::Kinetic => (
            "kinetic_energy",
            s["balance"]["last"]["kinetic_energy"]["energy"].as_f64(),
        ),
        Check::FirstLaw => {
            let terms: Vec<f64> = ["e_in", "e_out", "e_source", "e_radiation", "storage"]
                .iter()
                .filter_map(|k| f[*k].as_f64())
                .collect();
            let v = (terms.len() == 5).then(|| terms.iter().map(|x| x * x).sum::<f64>().sqrt());
            ("first_law_norm", v)
        }
        Check::Radiation => (
            "first_law_e_radiation",
            f["e_radiation"].as_f64().filter(|v| *v != 0.0),
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Installed programs have no `benchmarks/` folder: the built-in table
    /// must hold a run of every case with its default iteration count.
    #[test]
    fn built_in_references_cover_every_case() {
        let refs: Refs = serde_json::from_str(BUILT_IN_REFS).unwrap();
        for c in &CASES {
            let start = format!("{}/", c.id);
            let end = match c.radiation_interval {
                Some(_) => format!("/{}/b100000", c.default_steps),
                None => format!("/{}", c.default_steps),
            };
            assert!(
                refs.keys()
                    .any(|k| k.starts_with(&start) && k.ends_with(&end)),
                "no reference for {}",
                c.id
            );
        }
        assert!(refs.values().all(|v| v.is_finite() && *v != 0.0));
    }

    #[test]
    fn a_missing_reference_is_not_a_failure() {
        let (s, note) = judge("k", 1.0, None, 1e-6);
        assert_eq!(s, Status::NoReference);
        assert!(note.unwrap().contains("no reference for k"));
        assert_eq!(judge("k", 1.0, Some(1.0), 1e-6).0, Status::Ok);
        assert_eq!(judge("k", 1.0, Some(1.1), 1e-6).0, Status::Invalid);
    }

    #[test]
    fn a_named_table_must_exist_and_parse() {
        let dir = std::env::temp_dir().join(format!("foehn-suite-refs-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut a = SuiteInput {
            references: Some(dir.join("missing.json")),
            ..Default::default()
        };
        assert!(read_refs(&a).unwrap_err().to_string().contains("not found"));
        a.record_reference = true;
        assert!(read_refs(&a).unwrap().is_empty());
        let bad = dir.join("bad.json");
        std::fs::write(&bad, "{").unwrap();
        a.references = Some(bad);
        assert!(read_refs(&a).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
