//! `bench.json`: one result file per benchmark run (benchmark suite, B1).
//!
//! The file is the unit that users send in by pull request
//! (`benchmarks/results/`); the results table in `docs/benchmarks/` is
//! generated from all of them. It holds hardware, system, code version, case,
//! size and metrics, and nothing personal: the submitter name is optional and
//! only what the submitter writes into `submitter` is published.

use serde::{Deserialize, Serialize};

/// Value of `format`.
pub const FORMAT: &str = "foehncraft.bench-result";
/// Value of `format_version`; raised when a field changes meaning.
pub const FORMAT_VERSION: u32 = 1;

/// One benchmark run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BenchResult {
    /// Always [`FORMAT`].
    pub format: String,
    /// Always [`FORMAT_VERSION`].
    pub format_version: u32,
    /// Date of the run (UTC, YYYY-MM-DD).
    pub date_utc: String,
    /// Optional name or handle the submitter wants shown.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub submitter: Option<String>,
    /// Code that ran.
    pub code: CodeInfo,
    /// Machine that ran it.
    pub hardware: HardwareInfo,
    /// What was run.
    pub case: CaseInfo,
    /// What was measured.
    pub metrics: Metrics,
}

/// Code version.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CodeInfo {
    /// Release version, e.g. `1.6.0`.
    pub version: String,
    /// Git commit (with `-dirty` for a modified work tree).
    pub commit: String,
    /// Cargo features of the build (`hdf5`, `metis`, `cuda`, `mpi`).
    #[serde(default)]
    pub features: Vec<String>,
}

/// Machine description.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HardwareInfo {
    /// Operating system and architecture, e.g. `macos-aarch64`.
    pub platform: String,
    /// OS release text, free form, optional.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub os_version: Option<String>,
    /// CPU model.
    pub cpu: String,
    /// Physical cores, if known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpu_cores: Option<u32>,
    /// Host memory in GiB, if known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub memory_gib: Option<f64>,
    /// GPU model, `null` for CPU runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gpu: Option<String>,
    /// GPU memory in GiB, if known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gpu_memory_gib: Option<f64>,
    /// GPU memory type, e.g. `GDDR6`, `HBM2e`, if known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gpu_memory_type: Option<String>,
}

/// Case and size.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CaseInfo {
    /// Suite case id, e.g. `steady-sst-channel`, `transient-cylinder`, `g1`.
    pub id: String,
    /// Cells.
    pub cells: u64,
    /// `cpu` or `gpu`.
    pub backend: String,
    /// Threads per rank.
    pub threads: u32,
    /// MPI ranks.
    #[serde(default = "one")]
    pub ranks: u32,
    /// Iterations (or steps) timed, after warm-up.
    pub iterations: u32,
    /// Radiation bundles (rays) per call, radiation cases only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bundles: Option<u64>,
    /// Iterations between two radiation calls, radiation cases only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radiation_interval: Option<u32>,
}

fn one() -> u32 {
    1
}

/// Outcome of the run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    /// Ran and the check value matched.
    Ok,
    /// Ran, but the check value did not match: not ranked.
    Invalid,
    /// Ran, but there is no reference value for this case, size and iteration
    /// count to check it against: not ranked.
    NoReference,
    /// The size did not fit in memory.
    OutOfMemory,
    /// Failed for another reason.
    Failed,
}

/// Measurements.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Metrics {
    /// Outcome.
    pub status: Status,
    /// Seconds per iteration (median); required for `ok`, `invalid` and
    /// `no_reference`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seconds_per_iteration: Option<f64>,
    /// Million cell-iterations per second; derived, kept for the table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mcell_iterations_per_s: Option<f64>,
    /// Peak memory in GiB (host, or device for GPU runs), if measured.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub peak_memory_gib: Option<f64>,
    /// Memory the run estimated it needs in GiB (host), before it started.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub memory_estimate_gib: Option<f64>,
    /// Energy per iteration in joules, if the machine can report it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub joules_per_iteration: Option<f64>,
    /// Name of the check quantity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check_name: Option<String>,
    /// Value of the check quantity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check_value: Option<f64>,
    /// Reference value of the check quantity; absent for `no_reference`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub check_reference: Option<f64>,
    /// Free text for `failed`, `no_reference` and `out_of_memory`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

impl BenchResult {
    /// Parses and validates a `bench.json` text.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let r: Self = serde_json::from_str(text).map_err(|e| format!("not a bench result: {e}"))?;
        r.validate()?;
        Ok(r)
    }

    /// JSON text, pretty printed, with a trailing newline.
    pub fn to_json(&self) -> String {
        let mut s = serde_json::to_string_pretty(self).expect("bench result serialises");
        s.push('\n');
        s
    }

    /// Fills `mcell_iterations_per_s` from the time per iteration.
    pub fn derive(&mut self) {
        if let Some(t) = self.metrics.seconds_per_iteration.filter(|t| *t > 0.0) {
            self.metrics.mcell_iterations_per_s = Some(self.case.cells as f64 / t / 1.0e6);
        }
    }

    /// Checks the rules the table generator relies on.
    pub fn validate(&self) -> Result<(), String> {
        if self.format != FORMAT {
            return Err(format!("format must be \"{FORMAT}\""));
        }
        if self.format_version != FORMAT_VERSION {
            return Err(format!("format_version must be {FORMAT_VERSION}"));
        }
        let d = self.date_utc.as_bytes();
        if d.len() != 10 || d[4] != b'-' || d[7] != b'-' {
            return Err("date_utc must be YYYY-MM-DD".into());
        }
        for (name, v) in [
            ("code.version", &self.code.version),
            ("code.commit", &self.code.commit),
            ("hardware.platform", &self.hardware.platform),
            ("hardware.cpu", &self.hardware.cpu),
            ("case.id", &self.case.id),
        ] {
            if v.trim().is_empty() {
                return Err(format!("{name} is empty"));
            }
        }
        if !matches!(self.case.backend.as_str(), "cpu" | "gpu") {
            return Err("case.backend must be \"cpu\" or \"gpu\"".into());
        }
        if self.case.backend == "gpu" && self.hardware.gpu.is_none() {
            return Err("a gpu run needs hardware.gpu".into());
        }
        if self.case.cells == 0 || self.case.threads == 0 || self.case.ranks == 0 {
            return Err("case.cells, threads and ranks must be positive".into());
        }
        let m = &self.metrics;
        let timed = matches!(m.status, Status::Ok | Status::Invalid | Status::NoReference);
        if timed {
            match m.seconds_per_iteration {
                Some(t) if t.is_finite() && t > 0.0 => {}
                _ => return Err("seconds_per_iteration must be a positive number".into()),
            }
            if self.case.iterations == 0 {
                return Err("case.iterations must be positive for a timed run".into());
            }
            if m.check_value.is_none() {
                return Err("a timed run needs check_value".into());
            }
            if (m.status == Status::NoReference) != m.check_reference.is_none() {
                return Err(
                    "check_reference is required for ok and invalid runs and absent for no_reference"
                        .into(),
                );
            }
        }
        for (name, v) in [
            ("peak_memory_gib", m.peak_memory_gib),
            ("joules_per_iteration", m.joules_per_iteration),
            ("hardware.memory_gib", self.hardware.memory_gib),
        ] {
            if v.is_some_and(|x| !x.is_finite() || x < 0.0) {
                return Err(format!("{name} must be a non-negative number"));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> BenchResult {
        let mut r = BenchResult {
            format: FORMAT.into(),
            format_version: FORMAT_VERSION,
            date_utc: "2026-12-02".into(),
            submitter: None,
            code: CodeInfo {
                version: "1.6.0".into(),
                commit: "abc1234".into(),
                features: vec!["hdf5".into(), "metis".into()],
            },
            hardware: HardwareInfo {
                platform: "linux-x86_64".into(),
                os_version: None,
                cpu: "Test CPU".into(),
                cpu_cores: Some(8),
                memory_gib: Some(32.0),
                gpu: None,
                gpu_memory_gib: None,
                gpu_memory_type: None,
            },
            case: CaseInfo {
                id: "steady-sst-channel".into(),
                cells: 1_600_000,
                backend: "cpu".into(),
                threads: 8,
                ranks: 1,
                iterations: 100,
                bundles: None,
                radiation_interval: None,
            },
            metrics: Metrics {
                status: Status::Ok,
                seconds_per_iteration: Some(0.8),
                mcell_iterations_per_s: None,
                peak_memory_gib: Some(3.1),
                memory_estimate_gib: None,
                joules_per_iteration: None,
                check_name: Some("pressure_drop".into()),
                check_value: Some(1.0),
                check_reference: Some(1.0),
                note: None,
            },
        };
        r.derive();
        r
    }

    #[test]
    fn round_trip_and_derived_rate() {
        let r = sample();
        assert_eq!(r.metrics.mcell_iterations_per_s, Some(2.0));
        let back = BenchResult::from_json(&r.to_json()).unwrap();
        assert_eq!(back, r);
    }

    #[test]
    fn rejects_bad_files() {
        let mut r = sample();
        r.case.backend = "gpu".into();
        assert!(r.validate().unwrap_err().contains("hardware.gpu"));
        let mut r = sample();
        r.metrics.seconds_per_iteration = None;
        assert!(r.validate().is_err());
        let mut r = sample();
        r.date_utc = "2 Dec 2026".into();
        assert!(r.validate().is_err());
        let mut r = sample();
        r.metrics.status = Status::OutOfMemory;
        r.metrics.seconds_per_iteration = None;
        assert!(r.validate().is_ok());
    }

    #[test]
    fn a_run_without_reference_carries_none() {
        let mut r = sample();
        r.metrics.status = Status::NoReference;
        assert!(r.validate().is_err(), "a reference value with no_reference");
        r.metrics.check_reference = None;
        assert!(r.validate().is_ok());
        assert!(r.to_json().contains("\"no_reference\""));
        r.metrics.status = Status::Ok;
        assert!(r.validate().is_err(), "ok without a reference value");
    }
}
