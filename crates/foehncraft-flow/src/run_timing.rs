//! Where the wall time of a run goes, while it runs: the seconds of every
//! phase per outer iteration (steady) or time step (`timing.csv`), a
//! message for an iteration that takes much longer than the ones before
//! with the phase and the likely reason (`RUN029`), and the findings with
//! the settings that help (`timing.json`, the log, the tool `post.timing`).
//!
//! The numbers are read from the solver's own clocks ([`Timings`]) and, on
//! Linux, from `/proc/self/stat` (busy cores, pages read back from the
//! disk). Nothing here changes the solution: the clock only decides when a
//! row is printed.

use crate::device::MultigridSlot;
use crate::diag;
use crate::monitor::History;
use crate::simplec::{Residuals, Timings};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The phases of a row, in the order of the columns of `timing.csv`, with
/// their plain names.
pub const PHASES: [(&str, &str); 10] = [
    ("gradients", "gradients and limiters"),
    ("momentum_assembly", "momentum assembly"),
    ("momentum_solve", "momentum solver"),
    ("pressure_assembly", "pressure assembly"),
    ("pressure_solve", "pressure solver"),
    ("multigrid_setup", "multigrid setup"),
    ("turbulence", "turbulence model"),
    ("scalars", "scalars and energy"),
    ("spray", "sprays"),
    (
        "other",
        "everything else (output, monitors, radiation, chemistry)",
    ),
];
const PRESSURE_SOLVE: usize = 4;
const SETUP: usize = 5;
const OTHER: usize = 9;

/// A run prints a row of the log at least this often (seconds), also
/// between the rows of `[solver] log_every`.
const LOG_SECONDS: f64 = 30.0;
/// Rows an iteration is compared with.
const WINDOW: usize = 30;
/// Fewest rows before an iteration is called slow.
const FEWEST: usize = 6;
/// An iteration is slow above this multiple of the median ...
const SLOW_FACTOR: f64 = 1.8;
/// ... and at least this much above it (s).
const SLOW_SECONDS: f64 = 1.0;
/// Slow iterations that print a line; the others are counted and are in
/// `run.jsonl`.
const SLOW_LINES: usize = 5;
/// The analysis covers at least this many of the last rows (all of them in
/// a run of up to twice as many).
const KEPT: usize = 2000;
/// Runs shorter than this have no findings (s).
const SHORT: f64 = 10.0;

/// One iteration or step.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Row {
    /// Iteration or step.
    pub index: usize,
    /// Wall time since the row before (s).
    pub wall: f64,
    /// Seconds per phase ([`PHASES`]).
    pub phases: [f64; 10],
    /// Iterations of the (last) pressure solve.
    pub pressure_iterations: usize,
    /// Full setups of the pressure multigrid.
    pub full: usize,
    /// Refreshes of the pressure multigrid.
    pub refreshed: usize,
    /// Cores busy on average (Linux).
    pub cores: Option<f64>,
    /// Pages read back from the disk (Linux): a sign of too little memory.
    pub page_reads: Option<u64>,
}

/// What the findings need to know about the run.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Facts {
    /// `iteration` or `step`.
    pub unit: &'static str,
    /// Cells of the mesh.
    pub cells: usize,
    /// CPU threads; `None` on a GPU.
    pub threads: Option<usize>,
    /// `[solver] amg_rebuild`.
    pub rebuild: usize,
    /// Whether a rebuild may only refresh the values (`[solver]
    /// multigrid_refresh = "values"`).
    pub refresh: bool,
    /// `[solver.pressure] max_iter`.
    pub pressure_cap: usize,
    /// Mean distance of the two cells of a face in the cell order, as a
    /// share of all cells.
    pub spread: f64,
}

/// A finding: what costs time, and what helps.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Finding {
    /// Short name, for scripts.
    pub id: String,
    /// What the clocks show.
    pub finding: String,
    /// What to do.
    pub advice: String,
    /// The settings, as `--set` takes them; empty when none helps.
    pub fix: Vec<String>,
}

/// The seconds of a phase.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Phase {
    /// The column of `timing.csv`.
    pub phase: String,
    /// Seconds.
    pub seconds: f64,
    /// Share of the wall time.
    pub share: f64,
}

/// `timing.json`: where the wall time went in the last `count` iterations
/// or steps up to `at` (all of this run, or at least the last 2000).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
pub struct Analysis {
    /// `foehncraft-timing`.
    pub format: String,
    /// Version of the layout.
    pub version: u32,
    /// `iteration` or `step`.
    pub unit: String,
    /// The last iteration or step.
    pub at: usize,
    /// Iterations or steps covered.
    pub count: usize,
    /// Cells of the mesh.
    pub cells: usize,
    /// CPU threads; absent on a GPU.
    pub threads: Option<usize>,
    /// Wall time (s).
    pub wall: f64,
    /// Median seconds of an iteration or step, over the last 30.
    pub median: f64,
    /// The phases, largest first.
    pub phases: Vec<Phase>,
    /// Cores busy on average (Linux).
    pub cores_busy: Option<f64>,
    /// Iterations or steps far above the median (`RUN029`).
    pub slow: usize,
    /// Seconds above the median in those.
    pub slow_seconds: f64,
    /// What costs time and what helps, most important first.
    pub findings: Vec<Finding>,
}

fn median(v: impl Iterator<Item = f64>) -> f64 {
    let mut v: Vec<f64> = v.collect();
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

/// Whether `row` took much longer than the rows before it.
fn is_slow(row: &Row, before: &[Row]) -> bool {
    let before = &before[before.len().saturating_sub(WINDOW)..];
    let m = median(before.iter().map(|r| r.wall));
    before.len() >= FEWEST && row.wall > SLOW_FACTOR * m && row.wall > m + SLOW_SECONDS
}

/// The sentence for a slow row: the phase that grew most over its median
/// and the likely reason.
fn explain(row: &Row, before: &[Row], f: &Facts) -> String {
    let before = &before[before.len().saturating_sub(WINDOW)..];
    let usual = |p: usize| median(before.iter().map(|r| r.phases[p]));
    let (p, extra) = (0..PHASES.len())
        .map(|p| (p, row.phases[p] - usual(p)))
        .fold((0, f64::NEG_INFINITY), |a, b| if b.1 > a.1 { b } else { a });
    let mut s = format!(
        "{} {} took {:.1} s instead of {:.1} s; most of it in the {}: {:.1} s instead of {:.1} s",
        f.unit,
        row.index,
        row.wall,
        median(before.iter().map(|r| r.wall)),
        PHASES[p].1,
        row.phases[p],
        row.phases[p] - extra
    );
    let its = median(before.iter().map(|r| r.pressure_iterations as f64));
    if p == PRESSURE_SOLVE && row.pressure_iterations as f64 > 1.3 * its {
        s.push_str(&format!(
            ", {} pressure iterations instead of {its}",
            row.pressure_iterations
        ));
        if row.refreshed > 0 && row.full == 0 {
            s.push_str(" on a multigrid that was only refreshed");
        } else if row.refreshed + row.full == 0 {
            s.push_str(" on a multigrid of an earlier iteration");
        }
        if row.pressure_iterations >= f.pressure_cap {
            s.push_str(" (the limit)");
        }
    }
    if p == SETUP && row.full > 0 && before.iter().filter(|r| r.full > 0).count() < WINDOW / 3 {
        s.push_str(", a full setup");
    }
    if row.page_reads.is_some_and(|n| n > 1000) {
        s.push_str("; the machine read memory back from the disk");
    } else if let (Some(c), n) = (row.cores, median(before.iter().filter_map(|r| r.cores)))
        && c < 0.6 * n
    {
        s.push_str(&format!("; only {c:.1} cores were busy instead of {n:.1}"));
    }
    s
}

/// The analysis of the rows of a run.
pub fn analyse(rows: &[Row], f: &Facts) -> Analysis {
    let n = rows.len();
    let wall: f64 = rows.iter().map(|r| r.wall).sum();
    let part = |x: f64| if wall > 0.0 { x / wall } else { 0.0 };
    let seconds = |p: usize| rows.iter().map(|r| r.phases[p]).sum::<f64>();
    let mut phases: Vec<Phase> = (0..PHASES.len())
        .map(|p| Phase {
            phase: PHASES[p].0.into(),
            seconds: seconds(p),
            share: part(seconds(p)),
        })
        .filter(|p| p.seconds > 0.0)
        .collect();
    phases.sort_by(|a, b| b.seconds.total_cmp(&a.seconds));
    let timed: f64 = rows
        .iter()
        .filter(|r| r.cores.is_some())
        .map(|r| r.wall)
        .sum();
    let cores_busy = (timed > 0.0).then(|| {
        rows.iter()
            .filter_map(|r| r.cores.map(|c| c * r.wall))
            .sum::<f64>()
            / timed
    });
    let (mut slow, mut slow_seconds) = (0, 0.0);
    for k in 0..n {
        if is_slow(&rows[k], &rows[..k]) {
            slow += 1;
            slow_seconds +=
                rows[k].wall - median(rows[k.saturating_sub(WINDOW)..k].iter().map(|r| r.wall));
        }
    }
    let mut found: Vec<(f64, Finding)> = Vec::new();
    let mut add = |weight: f64, id: &str, finding: String, advice: &str, fix: &[String]| {
        found.push((
            weight,
            Finding {
                id: id.into(),
                finding,
                advice: advice.into(),
                fix: fix.to_vec(),
            },
        ));
    };
    if n >= FEWEST && wall >= SHORT {
        let share = |x: f64| format!("{:.0} %", 100.0 * x);
        let reads: u64 = rows.iter().filter_map(|r| r.page_reads).sum();
        if reads as usize > 1000 * n {
            add(
                2.0,
                "memory",
                format!(
                    "the machine reads memory back from the disk ({} pages per {})",
                    reads as usize / n,
                    f.unit
                ),
                "The run needs more memory than is free. Close other programs, use a machine with more memory or a coarser mesh.",
                &[],
            );
        }
        if let (Some(t), Some(c)) = (f.threads, cores_busy)
            && t > 1
            && c < 0.6 * t as f64
        {
            add(
                1.0 - c / t as f64,
                "idle-cores",
                format!("only {c:.1} of {t} cores are busy on average"),
                "Look for other programs on the machine, for a slow disk under the output directory, and give the run no more threads than the machine has real cores.",
                &[],
            );
        }
        if f.cells > 200_000 && f.spread > 0.1 {
            add(
                0.5,
                "cell-order",
                format!(
                    "neighbouring cells lie far apart in memory (on average {} of the mesh)",
                    share(f.spread)
                ),
                "Renumber the cells. In a test with 1 million cells in random order this more than halved the time.",
                &["mesh.renumber=rcm".into()],
            );
        }
        let capped = rows
            .iter()
            .filter(|r| r.pressure_iterations >= f.pressure_cap)
            .count();
        if f.pressure_cap > 0 && capped * 10 > n {
            add(
                part(seconds(PRESSURE_SOLVE)),
                "pressure-limit",
                format!(
                    "the pressure solver stops at its limit of {} iterations in {capped} of {n} {}s",
                    f.pressure_cap, f.unit
                ),
                "The equation is not solved well enough, so the run also needs more iterations. Look for very flat or skewed cells, and try lower relaxation factors before a higher limit.",
                &[],
            );
        }
        // pressure iterations after a refresh against those after a full
        // setup
        let its = |full: bool| -> Vec<f64> {
            rows.iter()
                .filter(|r| {
                    if full {
                        r.full > 0
                    } else {
                        r.full == 0 && r.refreshed > 0
                    }
                })
                .map(|r| r.pressure_iterations as f64)
                .collect()
        };
        let (a, b) = (its(true), its(false));
        if f.refresh && a.len() >= 5 && b.len() >= 5 {
            let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
            let (a, b) = (mean(&a), mean(&b));
            if b > 1.4 * a {
                add(
                    part(seconds(PRESSURE_SOLVE)) * (1.0 - a / b),
                    "refresh",
                    format!(
                        "the pressure solver needs {b:.0} iterations after a refresh of the multigrid and {a:.0} after a full setup"
                    ),
                    "Set the multigrid up in full each time.",
                    &["solver.multigrid_refresh=full".into()],
                );
            }
        }
        let setup = part(seconds(SETUP));
        if setup > 0.35 && f.rebuild < 5 {
            add(
                setup,
                "multigrid-setup",
                format!(
                    "the multigrid setup takes {} of the time, with a rebuild every {}",
                    share(setup),
                    if f.rebuild == 1 {
                        f.unit.to_string()
                    } else {
                        format!("{} {}s", f.rebuild, f.unit)
                    }
                ),
                "Rebuild it less often. Watch the pressure iterations: when they rise much, go back.",
                &["solver.amg_rebuild=5".into()],
            );
        }
        let other = part(seconds(OTHER));
        if other > 0.3 {
            add(
                other,
                "other",
                format!("{} of the time is outside the flow equations", share(other)),
                "This is output, monitors, radiation or chemistry. Write files and evaluate monitors less often when they are the reason.",
                &[],
            );
        }
        if part(slow_seconds) > 0.05 {
            add(
                part(slow_seconds),
                "slow-iterations",
                format!(
                    "{slow} of {n} {}s took much longer than the others and cost {slow_seconds:.0} s",
                    f.unit
                ),
                "The messages RUN029 in run.jsonl name the reason of each.",
                &[],
            );
        }
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    Analysis {
        format: "foehncraft-timing".into(),
        version: 1,
        unit: f.unit.into(),
        at: rows.last().map_or(0, |r| r.index),
        count: n,
        cells: f.cells,
        threads: f.threads,
        wall,
        median: median(rows[n.saturating_sub(WINDOW)..].iter().map(|r| r.wall)),
        phases,
        cores_busy,
        slow,
        slow_seconds,
        findings: found.into_iter().map(|f| f.1).collect(),
    }
}

impl Analysis {
    /// The lines of the findings for the log: the finding, the advice and
    /// the settings.
    pub fn lines(&self) -> Vec<String> {
        self.findings
            .iter()
            .map(|f| {
                let fix: Vec<String> = f.fix.iter().map(|s| format!("--set {s}")).collect();
                let fix = if fix.is_empty() {
                    String::new()
                } else {
                    format!(" ({})", fix.join(" "))
                };
                format!("run time: {}. {}{fix}", f.finding, f.advice)
            })
            .collect()
    }
}

/// CPU seconds of the process and the pages it read from the disk (Linux).
fn process() -> Option<(f64, u64)> {
    // user and system time in ticks of 1/100 s, a constant of the kernel's
    // interface (proc(5), fields 12, 14 and 15); the name of the program in
    // brackets may hold blanks
    let s = std::fs::read_to_string("/proc/self/stat").ok()?;
    let v: Vec<&str> = s.rsplit_once(')')?.1.split_whitespace().collect();
    let n = |k: usize| v.get(k - 3)?.parse::<u64>().ok();
    Some(((n(14)? + n(15)?) as f64 / 100.0, n(12)?))
}

/// The mean distance of the two cells of an interior face in the cell
/// order, as a share of all cells.
pub fn spread(mesh: &foehncraft_mesh::Mesh) -> f64 {
    let ni = mesh.n_interior_faces();
    let sum: u64 = (0..ni)
        .map(|f| u64::from(mesh.owner[f].abs_diff(mesh.neighbour[f])))
        .sum();
    sum as f64 / (ni.max(1) as f64 * mesh.n_cells.max(1) as f64)
}

/// The threads of an executor from its description (`CPU, 16 threads`);
/// `None` on a GPU.
fn threads_of(device: &str) -> Option<usize> {
    let mut words = device.strip_prefix("CPU, ")?.split(' ');
    words.next()?.parse().ok()
}

/// The clock of a running case.
pub(crate) struct RunTiming {
    facts: Facts,
    rows: Vec<Row>,
    csv: History,
    json: PathBuf,
    last: Instant,
    seen: [f64; 10],
    slot: (usize, usize),
    process: Option<(f64, u64)>,
    logged: Instant,
    written: Option<Instant>,
    slow: usize,
}

impl RunTiming {
    /// The clock of a run that writes to `out`; `suffix` as in the other
    /// tables of the run, `after` keeps the rows of a continued table.
    pub(crate) fn new(
        out: &Path,
        suffix: &str,
        name: &str,
        mut facts: Facts,
        device: &str,
        after: Option<usize>,
    ) -> Result<Self> {
        facts.threads = threads_of(device);
        let steady = facts.unit == "iteration";
        let mut head = format!("{},wall", facts.unit);
        for (p, _) in PHASES {
            head.push(',');
            head.push_str(p);
        }
        head.push_str(
            ",pressure_iterations,pressure_setups,pressure_refreshes,cores_busy,page_reads",
        );
        let solve = if steady {
            crate::csvhead::Solve::Steady
        } else {
            crate::csvhead::Solve::Transient
        };
        Ok(RunTiming {
            csv: History::new(
                out,
                &format!("timing{suffix}.csv"),
                &crate::case::csv_preamble("timing", name, solve, None, &head),
                &head,
                after,
            )?,
            json: out.join(format!("timing{suffix}.json")),
            facts,
            rows: Vec::new(),
            last: Instant::now(),
            seen: [0.0; 10],
            slot: (0, 0),
            process: process(),
            logged: Instant::now(),
            written: None,
            slow: 0,
        })
    }

    /// The settings of the run now (a schedule may change them).
    pub(crate) fn settings(&mut self, s: &crate::simplec::Settings) {
        self.facts.rebuild = s.amg_rebuild;
        self.facts.refresh = s.multigrid_refresh == crate::simplec::MultigridRefresh::Values;
        self.facts.pressure_cap = s.pressure.max_iter;
    }

    /// Books iteration or step `index`, just finished. Returns the message
    /// when it took much longer than the ones before (`RUN029`).
    pub(crate) fn finished(
        &mut self,
        index: usize,
        t: &Timings,
        slots: &[MultigridSlot],
        r: &Residuals,
    ) -> Option<String> {
        let now = Instant::now();
        let wall = (now - self.last).as_secs_f64();
        let p = process();
        let sums = [
            t.gradients,
            t.momentum_assembly,
            t.momentum_solve,
            t.pressure_assembly,
            t.pressure_solve,
            t.amg_setup,
            t.turbulence,
            t.scalars,
            t.spray.total(),
            0.0,
        ];
        let mut phases: [f64; 10] = std::array::from_fn(|k| (sums[k] - self.seen[k]).max(0.0));
        phases[OTHER] = (wall - phases.iter().sum::<f64>()).max(0.0);
        let slot = slots
            .iter()
            .find(|b| b.slot == 0 && !b.energy)
            .map_or((0, 0), |b| (b.full, b.refreshed));
        let used = p.zip(self.process);
        let row = Row {
            index,
            wall,
            phases,
            pressure_iterations: r.pressure_iterations,
            full: slot.0.saturating_sub(self.slot.0),
            refreshed: slot.1.saturating_sub(self.slot.1),
            // the kernel counts in steps of 0.01 s
            cores: used
                .filter(|_| wall >= 0.1)
                .map(|(a, b)| ((a.0 - b.0) / wall).max(0.0)),
            page_reads: used.map(|(a, b)| a.1.saturating_sub(b.1)),
        };
        (self.last, self.seen, self.slot, self.process) = (now, sums, slot, p);
        let mut line = format!("{index},{wall:.4}");
        for s in row.phases {
            line.push_str(&format!(",{s:.4}"));
        }
        line.push_str(&format!(
            ",{},{},{},{},{}",
            row.pressure_iterations,
            row.full,
            row.refreshed,
            row.cores.map_or(String::new(), |c| format!("{c:.2}")),
            row.page_reads.map_or(String::new(), |c| c.to_string()),
        ));
        self.csv.row(&line);
        let slow = is_slow(&row, &self.rows).then(|| explain(&row, &self.rows, &self.facts));
        self.rows.push(row);
        if self.rows.len() > 2 * KEPT {
            self.rows.drain(..KEPT);
        }
        self.slow += usize::from(slow.is_some());
        slow
    }

    /// Whether a slow message still goes to the log.
    pub(crate) fn prints_slow(&self) -> bool {
        self.slow <= SLOW_LINES
    }

    /// Whether the last row of the log is so old that the next one is due.
    pub(crate) fn log_due(&self) -> bool {
        self.logged.elapsed().as_secs_f64() >= LOG_SECONDS
    }

    /// Writes the rows to the disk with a row of the log, and the analysis
    /// at most every half minute.
    pub(crate) fn flush(&mut self) -> Result<()> {
        self.logged = Instant::now();
        self.csv.flush()?;
        if self
            .written
            .is_none_or(|t| t.elapsed().as_secs_f64() >= LOG_SECONDS)
        {
            self.analysis()?;
        }
        Ok(())
    }

    /// The analysis up to now, also written to `timing.json`.
    pub(crate) fn analysis(&mut self) -> Result<Analysis> {
        self.csv.flush()?;
        let a = analyse(&self.rows, &self.facts);
        std::fs::write(&self.json, serde_json::to_string_pretty(&a)? + "\n")?;
        self.written = Some(Instant::now());
        Ok(a)
    }

    /// The findings for the log during a run with slow iterations: once,
    /// after the first 20.
    pub(crate) fn early(&mut self) -> Result<Vec<String>> {
        if self.rows.len() != 20 || self.rows.iter().map(|r| r.wall).sum::<f64>() < 60.0 {
            return Ok(Vec::new());
        }
        Ok(self.analysis()?.lines())
    }
}

/// The code of a slow iteration.
pub(crate) const SLOW: &str = diag::RUN_SLOW;

/// Reads the analysis of a finished, stopped or running case from its
/// output directory.
pub fn read(dir: &Path) -> Result<Analysis> {
    let file = dir.join("timing.json");
    let missing = |e: String| {
        diag::err(diag::Diagnostic::new(
            diag::RUN_NO_TIMING,
            format!("no run time analysis in {}: {e}", dir.display()),
        ))
    };
    let text = std::fs::read_to_string(&file).map_err(|e| missing(e.to_string()))?;
    serde_json::from_str(&text).map_err(|e| missing(e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn facts() -> Facts {
        Facts {
            unit: "iteration",
            cells: 1_000_000,
            threads: Some(16),
            rebuild: 10,
            refresh: true,
            pressure_cap: 100,
            spread: 0.01,
        }
    }

    /// `n` rows of 10 s: 4 s pressure solver, 2 s setup, 4 s the rest.
    fn rows(n: usize) -> Vec<Row> {
        (1..=n)
            .map(|index| {
                let mut r = Row {
                    index,
                    wall: 10.0,
                    pressure_iterations: 12,
                    cores: Some(15.0),
                    page_reads: Some(0),
                    ..Row::default()
                };
                r.phases[PRESSURE_SOLVE] = 4.0;
                r.phases[SETUP] = 2.0;
                r.phases[0] = 4.0;
                r
            })
            .collect()
    }

    fn ids(rows: &[Row], f: &Facts) -> Vec<String> {
        analyse(rows, f)
            .findings
            .into_iter()
            .map(|f| f.id)
            .collect()
    }

    #[test]
    fn a_healthy_run_has_no_findings() {
        assert_eq!(ids(&rows(40), &facts()), Vec::<String>::new());
        let a = analyse(&rows(40), &facts());
        assert_eq!((a.count, a.at, a.slow), (40, 40, 0));
        assert!((a.wall - 400.0).abs() < 1e-9 && a.median == 10.0);
        assert_eq!(a.phases.len(), 3);
        // no rows at all
        assert_eq!(analyse(&[], &facts()).wall, 0.0);
    }

    #[test]
    fn each_cause_is_named() {
        let (r, f) = (rows(40), facts());
        let one = |change: &dyn Fn(&mut Row)| {
            let mut r = r.clone();
            r.iter_mut().for_each(change);
            ids(&r, &f)
        };
        assert_eq!(one(&|r| r.cores = Some(3.0)), ["idle-cores"]);
        assert_eq!(one(&|r| r.page_reads = Some(50_000)), ["memory"]);
        assert_eq!(one(&|r| r.pressure_iterations = 100), ["pressure-limit"]);
        assert_eq!(one(&|r| r.phases[OTHER] = 4.0), ["other"]);
        let every = one(&|r| {
            if r.index % 2 == 0 {
                (r.full, r.pressure_iterations) = (1, 10);
            } else {
                (r.refreshed, r.pressure_iterations) = (1, 23);
            }
        });
        assert_eq!(every, ["refresh"]);
        let mut g = f.clone();
        g.spread = 0.3;
        assert_eq!(ids(&r, &g), ["cell-order"]);
        g = f.clone();
        g.rebuild = 1;
        let mut s = r.clone();
        s.iter_mut().for_each(|r| r.phases[SETUP] = 5.0);
        assert_eq!(ids(&s, &g), ["multigrid-setup"]);
        assert_eq!(ids(&s, &f), Vec::<String>::new());
        // a GPU run does not keep the cores busy
        g.threads = None;
        let mut s = r.clone();
        s.iter_mut().for_each(|r| r.cores = Some(1.0));
        assert_eq!(ids(&s, &g), Vec::<String>::new());
    }

    #[test]
    fn a_slow_iteration_names_its_phase() {
        let f = facts();
        let mut r = rows(20);
        let before = r.clone();
        r[19].wall = 40.0;
        r[19].phases[PRESSURE_SOLVE] = 34.0;
        r[19].pressure_iterations = 90;
        r[19].refreshed = 1;
        assert!(is_slow(&r[19], &before[..19]));
        assert_eq!(
            explain(&r[19], &before[..19], &f),
            "iteration 20 took 40.0 s instead of 10.0 s; most of it in the pressure solver: \
             34.0 s instead of 4.0 s, 90 pressure iterations instead of 12 on a multigrid that \
             was only refreshed"
        );
        assert_eq!(ids(&r, &f), ["slow-iterations"]);
        // too few rows to compare with, and a small difference
        assert!(!is_slow(&r[19], &before[..3]));
        r[19].wall = 15.0;
        assert!(!is_slow(&r[19], &before[..19]));
    }

    #[test]
    fn the_threads_come_from_the_executor() {
        assert_eq!(threads_of("CPU, 16 threads"), Some(16));
        assert_eq!(threads_of("CUDA, Tesla T4"), None);
    }
}
