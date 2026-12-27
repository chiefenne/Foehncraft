//! `engine.report` (engine stage EN3): the numbers of an engine cycle from
//! the `engine.csv` of a run ([`crate::crank`]).
//!
//! - **Cycles** are counted from the start angle of the run, each one
//!   period of the bundle long; a cycle the run did not finish is listed
//!   and left out of the statistics.
//! - **Indicated work** W = ∮ p dV over a cycle (trapezoidal rule on the
//!   rows, second order in the step), and per stroke, between the turning
//!   points of the volume. The indicated mean effective pressure is W over
//!   the displaced volume (Heywood 1988, section 2.6).
//!   The cells that count as the cylinder change when the last valve closes
//!   and when the first one opens; that jump of the volume is no work and is
//!   left out.
//! - **Closed periods**, from the closing of the last valve to the opening
//!   of the first: the trapped mass and its largest change, and the
//!   polytropic exponent n of the compression and of the expansion, the
//!   slope −d ln p/d ln V of a straight line fitted through the rows (Heywood
//!   1988, section 9.2.2).
//! - **Cycle statistics** over the complete cycles: mean, standard
//!   deviation (n − 1), coefficient of variation and the 95 % confidence
//!   interval of the mean (Student's t), and the curves of the mean cycle
//!   with the deviation at every angle (`engine_cycles.csv`).
//! - **Phase averages of the fields**: the field files that the run wrote
//!   at the same crank angle of several cycles lie on the same mesh, so
//!   their mean and root mean square deviation are exact per cell; no field
//!   is moved between meshes (`fields_mean_<angle>.vtkhdf`).

use crate::diag::{self, Diagnostic};
use crate::plot;
use anyhow::Result;
use serde::Serialize;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Version of `engine_report.json`.
pub const FORMAT_VERSION: &str = "1.0";

/// Rows of the curves of the mean cycle at most.
const MAX_CURVE: usize = 7200;

fn bad(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::ENGINE_TABLE, msg))
}

/// The columns the report reads, in the order of [`Row::v`].
const COLUMNS: [&str; 9] = [
    "volume",
    "pressure",
    "mass",
    "temperature",
    "kinetic_energy",
    "turbulent_energy",
    "swirl_ratio",
    "tumble_ratio",
    "cross_tumble_ratio",
];
const VOLUME: usize = 0;
const PRESSURE: usize = 1;
const MASS: usize = 2;
const KINETIC: usize = 4;
const SWIRL: usize = 6;
const TUMBLE: usize = 7;

/// A row of `engine.csv`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Row {
    angle: f64,
    v: [f64; 9],
    /// The volume without the jumps where `closed` changes ([`sweep`]).
    swept: f64,
    closed: bool,
}

/// `engine.csv` of a run.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    /// The case.
    pub case: String,
    /// Engine speed (rev/min).
    pub speed: f64,
    /// Length of the cycle (degrees).
    pub cycle: f64,
    /// Crank angle at the time 0 (degrees).
    pub start_angle: f64,
    rows: Vec<Row>,
}

/// The turn of `engine.csv` into rows; every defect of the text is ENG003.
pub fn parse(text: &str) -> Result<Trace> {
    let (block, header) = crate::csvhead::split(text);
    let head: toml::Table =
        toml::from_str(&block).map_err(|e| bad(format!("the comment lines: {}", e.message())))?;
    if head.get("format").and_then(toml::Value::as_str) != Some("foehncraft-engine") {
        return Err(bad(
            "the comment lines do not say format = \"foehncraft-engine\"",
        ));
    }
    let number = |k: &str| -> Result<f64> {
        (head.get(k))
            .and_then(|v| v.as_float().or(v.as_integer().map(|i| i as f64)))
            .filter(|x| x.is_finite())
            .ok_or_else(|| bad(format!("the comment lines have no number `{k}`")))
    };
    let (speed, cycle) = (number("engine_speed")?, number("cycle_angle")?);
    let start_angle = number("start_angle")?;
    if speed <= 0.0 || cycle <= 0.0 {
        return Err(bad("`engine_speed` and `cycle_angle` must be positive"));
    }
    let names: Vec<&str> = header.unwrap_or("").split(',').map(str::trim).collect();
    let at = |n: &str| {
        (names.iter().position(|x| *x == n)).ok_or_else(|| bad(format!("no column `{n}`")))
    };
    let (angle, closed) = (at("crank_angle")?, at("closed")?);
    let mut index = [0; 9];
    for (i, n) in index.iter_mut().zip(COLUMNS) {
        *i = at(n)?;
    }
    let mut rows: Vec<Row> = Vec::new();
    let body = text.lines().skip_while(|l| l.starts_with('#')).skip(1);
    for (k, l) in body.enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let cells: Vec<&str> = l.split(',').collect();
        let get = |i: usize| -> Result<f64> {
            (cells.get(i))
                .and_then(|c| c.trim().parse::<f64>().ok())
                .ok_or_else(|| {
                    bad(format!(
                        "row {}: column `{}` is no number",
                        k + 1,
                        names.get(i).copied().unwrap_or("?")
                    ))
                })
        };
        let mut v = [0.0; 9];
        for (x, &i) in v.iter_mut().zip(&index) {
            *x = get(i)?;
        }
        let r = Row {
            angle: get(angle)?,
            v,
            swept: v[VOLUME],
            closed: get(closed)? != 0.0,
        };
        // (the temperature is NaN without an energy equation)
        let ok = |x: f64| x.is_finite() && x > 0.0;
        if !r.angle.is_finite() || !ok(r.v[VOLUME]) || !r.v[PRESSURE].is_finite() || !ok(r.v[MASS])
        {
            return Err(bad(format!(
                "row {}: the angle and the pressure must be finite, the volume and the mass \
                 positive",
                k + 1
            )));
        }
        if rows.last().is_some_and(|p| r.angle <= p.angle) {
            return Err(bad(format!(
                "row {}: the crank angle {} does not follow {}",
                k + 1,
                r.angle,
                rows.last().map_or(0.0, |p| p.angle)
            )));
        }
        rows.push(r);
    }
    if let [first, .., last] = &rows[..]
        && (last.angle - first.angle) / cycle > rows.len() as f64
    {
        return Err(bad(format!(
            "{} rows over {} degrees: fewer than one row per cycle",
            rows.len(),
            last.angle - first.angle
        )));
    }
    if rows.len() < 2 {
        return Err(bad(format!(
            "{} rows: a report needs two at least",
            rows.len()
        )));
    }
    sweep(&mut rows);
    Ok(Trace {
        case: (head.get("case"))
            .and_then(toml::Value::as_str)
            .unwrap_or("")
            .into(),
        speed,
        cycle,
        start_angle,
        rows,
    })
}

/// The volume that the piston sweeps. When the valves close or open, the
/// cylinder changes from the cells beyond the head plane to the region of
/// the bundle or back ([`crate::crank`]), which differ by the cells at the
/// valve. This jump of the volume is no work: over such a step the volume
/// changes by the mean of the steps before and after it.
fn sweep(rows: &mut [Row]) {
    let d: Vec<Option<f64>> = (rows.windows(2))
        .map(|w| (w[0].closed == w[1].closed).then(|| w[1].v[VOLUME] - w[0].v[VOLUME]))
        .collect();
    for i in 1..rows.len() {
        let step = d[i - 1].unwrap_or_else(|| {
            let near = [i.checked_sub(2), Some(i)].map(|k| *d.get(k?)?);
            let n = near.iter().flatten().count().max(1) as f64;
            near.iter().flatten().sum::<f64>() / n
        });
        rows[i].swept = rows[i - 1].swept + step;
    }
}

/// Part of the path between two turning points of the volume.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Stroke {
    /// Crank angles of its start and end (degrees).
    pub from: f64,
    /// See `from`.
    pub to: f64,
    /// Volumes at its start and end (m³).
    pub volume_from: f64,
    /// See `volume_from`.
    pub volume_to: f64,
    /// ∫ p dV, the work of the gas on the piston (J).
    pub work: f64,
}

/// A time in which every valve of the cylinder is closed.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ClosedPeriod {
    /// Crank angle of the closing: of the last row with an open valve (of
    /// the first row, when the run starts closed).
    pub from: f64,
    /// Crank angle of the last row before the opening.
    pub to: f64,
    /// The trapped mass (kg).
    pub trapped_mass: f64,
    /// The largest difference of the mass from it, over it.
    pub mass_change: f64,
    /// The largest pressure (Pa) and its crank angle.
    pub peak_pressure: f64,
    /// See `peak_pressure`.
    pub peak_angle: f64,
    /// The polytropic exponent −d ln p/d ln V of the compression, when the
    /// volume falls by a fifth at least.
    pub compression_exponent: Option<f64>,
    /// That of the expansion.
    pub expansion_exponent: Option<f64>,
}

/// One cycle of the run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Cycle {
    /// Number, from 1.
    pub cycle: usize,
    /// Crank angles of its start and end (degrees).
    pub from: f64,
    /// See `from`.
    pub to: f64,
    /// The run covers all of it.
    pub complete: bool,
    /// The largest pressure (Pa) and its crank angle.
    pub peak_pressure: f64,
    /// See `peak_pressure`.
    pub peak_angle: f64,
    /// ∮ p dV (J); of an unfinished cycle ∫ p dV so far.
    pub work: f64,
    /// Indicated mean effective pressure W/V_d (Pa), of a complete cycle.
    pub imep: Option<f64>,
    /// The strokes.
    pub strokes: Vec<Stroke>,
    /// The mass that came in and went out through the open valves (kg):
    /// the sums of the rises and of the falls of the mass from row to row.
    pub mass_in: f64,
    /// See `mass_in`.
    pub mass_out: f64,
    /// The mass at the smallest volume (kg).
    pub mass_at_tdc: f64,
    /// Swirl ratio at the smallest volume.
    pub swirl_at_tdc: f64,
    /// Tumble ratio at the smallest volume.
    pub tumble_at_tdc: f64,
    /// The largest amount of the tumble ratio and its crank angle.
    pub peak_tumble: f64,
    /// See `peak_tumble`.
    pub peak_tumble_angle: f64,
    /// Kinetic energy of the solved velocity at the smallest volume (J).
    pub kinetic_at_tdc: f64,
}

/// A quantity over the complete cycles.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Statistic {
    /// Its name, that of the entry of [`Cycle`].
    pub quantity: String,
    /// Mean.
    pub mean: f64,
    /// Standard deviation (n − 1), with two cycles at least.
    pub deviation: Option<f64>,
    /// Its share of the mean.
    pub variation: Option<f64>,
    /// Half the width of the 95 % confidence interval of the mean.
    pub confidence: Option<f64>,
}

/// The statistics over the cycles.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Statistics {
    /// The cycles in them.
    pub cycles: Vec<usize>,
    /// The quantities.
    pub quantities: Vec<Statistic>,
    /// The largest difference of the pressure between the last two cycles
    /// at the same angle, over the range of the pressure: how far the run is
    /// from a periodic state.
    pub periodicity: Option<f64>,
}

/// The mean of the fields at one crank angle over several cycles.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PhaseMean {
    /// Crank angle in the cycle (degrees).
    pub angle: f64,
    /// The files, relative to the folder of the run.
    pub files: Vec<String>,
    /// The file with the mean, `<field>_rms` and `cyclic_energy`, the
    /// kinetic energy ½ Σ (u − ū)² per mass of the change from cycle to
    /// cycle (m²/s²).
    pub mean: String,
    /// The largest `cyclic_energy` over the largest kinetic energy of the
    /// mean velocity.
    pub cyclic_share: f64,
}

/// `engine_report.json`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// [`FORMAT_VERSION`].
    pub format_version: String,
    /// The case.
    pub case: String,
    /// Engine speed (rev/min).
    pub speed: f64,
    /// Length of the cycle (degrees).
    pub cycle_angle: f64,
    /// Crank angles of the first and of the last row (degrees).
    pub from: f64,
    /// See `from`.
    pub to: f64,
    /// Rows of `engine.csv`.
    pub rows: usize,
    /// Smallest and largest volume of the cylinder (m³).
    pub volume_min: f64,
    /// See `volume_min`.
    pub volume_max: f64,
    /// The cycles.
    pub cycles: Vec<Cycle>,
    /// The closed periods.
    pub closed_periods: Vec<ClosedPeriod>,
    /// The statistics (`None` without a complete cycle).
    pub statistics: Option<Statistics>,
    /// The phase averages of the fields.
    pub phase_means: Vec<PhaseMean>,
    /// What the report leaves out, and why.
    pub notes: Vec<String>,
}

impl Report {
    /// The report in lines for people.
    pub fn lines(&self) -> Vec<String> {
        let mut v = vec![format!(
            "crank angle {} to {} degrees at {} rev/min, {} rows; volume {:.4} to {:.4} cm³",
            self.from,
            self.to,
            self.speed,
            self.rows,
            1e6 * self.volume_min,
            1e6 * self.volume_max
        )];
        for c in &self.cycles {
            v.push(format!(
                "cycle {}{}: peak pressure {:.4} bar at {:.1} degrees, work {:.4e} J{}, at the \
                 smallest volume {:.4e} kg, swirl {:.3}, tumble {:.3}",
                c.cycle,
                if c.complete { "" } else { " (not finished)" },
                1e-5 * c.peak_pressure,
                c.peak_angle,
                c.work,
                c.imep
                    .map_or(String::new(), |p| format!(" (IMEP {:.4} bar)", 1e-5 * p)),
                c.mass_at_tdc,
                c.swirl_at_tdc,
                c.tumble_at_tdc
            ));
        }
        for c in &self.closed_periods {
            let n = |x: Option<f64>| x.map_or("-".to_string(), |x| format!("{x:.4}"));
            v.push(format!(
                "closed from {:.1} to {:.1} degrees: trapped mass {:.6e} kg (change {:.1e}), \
                 polytropic exponent {} up, {} down",
                c.from,
                c.to,
                c.trapped_mass,
                c.mass_change,
                n(c.compression_exponent),
                n(c.expansion_exponent)
            ));
        }
        if let Some(s) = &self.statistics {
            for q in (s.quantities.iter()).filter(|q| q.deviation.is_some()) {
                v.push(format!(
                    "{} over {} cycles: {:.5e}, deviation {:.1e}",
                    q.quantity,
                    s.cycles.len(),
                    q.mean,
                    q.deviation.unwrap_or(0.0)
                ));
            }
            if let Some(p) = s.periodicity {
                v.push(format!(
                    "the pressure of the last two cycles differs by {:.2} % of its range",
                    100.0 * p
                ));
            }
        }
        for m in &self.phase_means {
            v.push(format!(
                "fields at {} degrees averaged over {} cycles: {}",
                m.angle,
                m.files.len(),
                m.mean
            ));
        }
        v.extend(self.notes.iter().cloned());
        v
    }
}

/// A curve of the mean cycle.
struct Curves {
    /// Angle from the start of the cycle.
    angles: Vec<f64>,
    /// Mean and standard deviation per column at every angle.
    values: Vec<[(f64, f64); 9]>,
}

impl Trace {
    fn at(&self, angle: f64) -> Row {
        let k = self.rows.partition_point(|r| r.angle < angle);
        let hi = self.rows[k.min(self.rows.len() - 1)];
        if k == 0 || k == self.rows.len() || hi.angle == angle {
            return Row { angle, ..hi };
        }
        let lo = self.rows[k - 1];
        let w = (angle - lo.angle) / (hi.angle - lo.angle);
        let mut v = lo.v;
        for (x, y) in v.iter_mut().zip(hi.v) {
            *x += w * (y - *x);
        }
        Row {
            angle,
            v,
            swept: lo.swept + w * (hi.swept - lo.swept),
            closed: lo.closed && hi.closed,
        }
    }

    /// The rows from `a` to `b`, with rows between two others at the ends.
    fn part(&self, a: f64, b: f64) -> Vec<Row> {
        let tol = 1e-6;
        let mut out: Vec<Row> = (self.rows.iter())
            .copied()
            .filter(|r| r.angle > a - tol && r.angle < b + tol)
            .collect();
        if out.first().is_none_or(|r| r.angle > a + tol) {
            out.insert(0, self.at(a));
        }
        if out.last().is_none_or(|r| r.angle < b - tol) {
            out.push(self.at(b));
        }
        out
    }

    fn end(&self) -> f64 {
        self.rows[self.rows.len() - 1].angle
    }

    fn cycle(&self, k: usize) -> Cycle {
        let from = self.rows[0].angle + k as f64 * self.cycle;
        let complete = from + self.cycle <= self.end() + 1e-6;
        let to = if complete {
            from + self.cycle
        } else {
            self.end()
        };
        let p = self.part(from, to);
        let peak = best(&p, |r| r.v[PRESSURE]);
        let tdc = best(&p, |r| -r.v[VOLUME]);
        let tumble = best(&p, |r| r.v[TUMBLE].abs());
        let strokes = strokes(&p);
        let w = work(&p);
        let vd = self.volumes();
        let (mut inn, mut out) = (0.0, 0.0);
        for w in p.windows(2).filter(|w| !w[0].closed && !w[1].closed) {
            let d = w[1].v[MASS] - w[0].v[MASS];
            if d > 0.0 {
                inn += d;
            } else {
                out -= d;
            }
        }
        Cycle {
            cycle: k + 1,
            from,
            to,
            complete,
            peak_pressure: peak.v[PRESSURE],
            peak_angle: peak.angle,
            work: w,
            imep: (complete && vd.1 > vd.0).then_some(w / (vd.1 - vd.0)),
            strokes,
            mass_in: inn,
            mass_out: out,
            mass_at_tdc: tdc.v[MASS],
            swirl_at_tdc: tdc.v[SWIRL],
            tumble_at_tdc: tdc.v[TUMBLE],
            peak_tumble: tumble.v[TUMBLE],
            peak_tumble_angle: tumble.angle,
            kinetic_at_tdc: tdc.v[KINETIC],
        }
    }

    fn volumes(&self) -> (f64, f64) {
        self.rows.iter().fold((f64::INFINITY, 0.0), |(a, b), r| {
            (a.min(r.swept), b.max(r.swept))
        })
    }

    fn closed_periods(&self) -> Vec<ClosedPeriod> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < self.rows.len() {
            if !self.rows[i].closed {
                i += 1;
                continue;
            }
            let n = (self.rows[i..].iter()).take_while(|r| r.closed).count();
            let p = &self.rows[i..i + n];
            let m0 = p[0].v[MASS];
            let peak = best(p, |r| r.v[PRESSURE]);
            let tdc = p
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.v[VOLUME].total_cmp(&b.1.v[VOLUME]))
                .map_or(0, |(k, _)| k);
            out.push(ClosedPeriod {
                from: self.rows[i.saturating_sub(1)].angle,
                to: p[n - 1].angle,
                trapped_mass: m0,
                mass_change: (p.iter())
                    .map(|r| (r.v[MASS] - m0).abs() / m0)
                    .fold(0.0, f64::max),
                peak_pressure: peak.v[PRESSURE],
                peak_angle: peak.angle,
                compression_exponent: exponent(&p[..=tdc]),
                expansion_exponent: exponent(&p[tdc..]),
            });
            i += n;
        }
        out
    }

    /// The mean cycle over the cycles `list` (indices from 0).
    fn curves(&self, list: &[usize]) -> Curves {
        let mut steps: Vec<f64> = (self.rows.windows(2))
            .map(|w| w[1].angle - w[0].angle)
            .collect();
        steps.sort_by(f64::total_cmp);
        let n = (self.cycle / steps[steps.len() / 2]).round();
        let n = (n.max(1.0) as usize).min(MAX_CURVE);
        let angles: Vec<f64> = (0..=n).map(|i| i as f64 * self.cycle / n as f64).collect();
        let start = self.rows[0].angle;
        let values = angles
            .iter()
            .map(|a| {
                let rows: Vec<Row> = (list.iter())
                    .map(|&k| self.at((start + k as f64 * self.cycle + a).min(self.end())))
                    .collect();
                std::array::from_fn(|c| {
                    let (m, s) = moments(rows.iter().map(|r| r.v[c]));
                    (m, s.unwrap_or(0.0))
                })
            })
            .collect();
        Curves { angles, values }
    }
}

/// The row with the largest `f` (the first one of equals).
fn best(p: &[Row], f: impl Fn(&Row) -> f64) -> Row {
    let mut b = p[0];
    for r in p {
        if f(r) > f(&b) {
            b = *r;
        }
    }
    b
}

fn work(p: &[Row]) -> f64 {
    p.windows(2)
        .map(|w| 0.5 * (w[0].v[PRESSURE] + w[1].v[PRESSURE]) * (w[1].swept - w[0].swept))
        .sum()
}

/// The parts of the path between the turning points of the volume; turns
/// smaller than a thousandth of its range do not count.
fn strokes(p: &[Row]) -> Vec<Stroke> {
    let (lo, hi) = (p.iter()).fold((f64::INFINITY, 0.0f64), |(a, b), r| {
        (a.min(r.swept), b.max(r.swept))
    });
    let small = 1e-3 * (hi - lo);
    if hi - lo <= 1e-9 * hi {
        return Vec::new();
    }
    // the turning points: the extreme row so far, once the volume has gone
    // back from it by more than `small`
    let mut turns = vec![0];
    let (mut ext, mut dir) = (0, 0.0f64);
    for (i, r) in p.iter().enumerate() {
        let d = r.swept - p[ext].swept;
        if dir == 0.0 {
            if d.abs() > small {
                dir = d.signum();
                ext = i;
            }
        } else if d * dir >= 0.0 {
            ext = i;
        } else if d.abs() > small {
            turns.push(ext);
            dir = -dir;
            ext = i;
        }
    }
    if turns.last() != Some(&(p.len() - 1)) {
        turns.push(p.len() - 1);
    }
    turns
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| Stroke {
            from: p[w[0]].angle,
            to: p[w[1]].angle,
            volume_from: p[w[0]].swept,
            volume_to: p[w[1]].swept,
            work: work(&p[w[0]..=w[1]]),
        })
        .collect()
}

/// −d ln p/d ln V by least squares (`None`: the volume changes by less than
/// a fifth, or a pressure is not positive).
fn exponent(p: &[Row]) -> Option<f64> {
    let (a, b) = (p.first()?.v[VOLUME], p.last()?.v[VOLUME]);
    if p.len() < 3 || a.max(b) < 1.25 * a.min(b) || p.iter().any(|r| r.v[PRESSURE] <= 0.0) {
        return None;
    }
    let n = p.len() as f64;
    let xy: Vec<(f64, f64)> = p
        .iter()
        .map(|r| (r.v[VOLUME].ln(), r.v[PRESSURE].ln()))
        .collect();
    let mx = xy.iter().map(|q| q.0).sum::<f64>() / n;
    let my = xy.iter().map(|q| q.1).sum::<f64>() / n;
    let sxx: f64 = xy.iter().map(|q| (q.0 - mx).powi(2)).sum();
    let sxy: f64 = xy.iter().map(|q| (q.0 - mx) * (q.1 - my)).sum();
    (sxx > 0.0).then_some(-sxy / sxx)
}

/// Mean and standard deviation (n − 1).
fn moments(v: impl Iterator<Item = f64> + Clone) -> (f64, Option<f64>) {
    let n = v.clone().count();
    let m = v.clone().sum::<f64>() / n as f64;
    let s = (n > 1).then(|| (v.map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt());
    (m, s)
}

fn statistic(name: &str, v: &[f64]) -> Statistic {
    let (mean, deviation) = moments(v.iter().copied());
    Statistic {
        quantity: name.into(),
        mean,
        deviation,
        variation: deviation.filter(|_| mean != 0.0).map(|s| s / mean.abs()),
        confidence: deviation
            .map(|s| crate::statistics::t975(v.len() - 1) * s / (v.len() as f64).sqrt()),
    }
}

/// What to report.
#[derive(Debug, Clone)]
pub struct Options {
    /// The folder of the run.
    pub run: PathBuf,
    /// The first cycle of the statistics and of the phase averages, from 1
    /// (the cycles before it run in).
    pub from_cycle: usize,
    /// Average the field files at the same crank angle of the cycles.
    pub fields: bool,
    /// The folder of the files of the report (`None`: write none).
    pub out: Option<PathBuf>,
}

/// The report of a run and the files written.
pub fn run(o: &Options) -> Result<(Report, Vec<PathBuf>)> {
    let path = o.run.join("engine.csv");
    let text = std::fs::read_to_string(&path).map_err(|e| {
        bad(format!(
            "{}: {e}; a run writes it with [engine.cylinder] in its case",
            path.display()
        ))
    })?;
    let t = parse(&text).map_err(|e| {
        let msg = diag::of_error(&e).message;
        bad(format!("{}: {msg}", path.display()))
    })?;
    let mut report = of_trace(&t, o.from_cycle);
    let mut files = Vec::new();
    if let Some(out) = &o.out {
        std::fs::create_dir_all(out)?;
        if o.fields {
            phase_means(&t, o, out, &mut report, &mut files)?;
        }
        write_files(&t, &report, out, &mut files)?;
        let f = out.join("engine_report.json");
        std::fs::write(&f, serde_json::to_string_pretty(&report)? + "\n")?;
        files.push(f);
    }
    Ok((report, files))
}

/// The report of a trace, with the statistics from the cycle `from_cycle`
/// on (from 1).
pub fn of_trace(t: &Trace, from_cycle: usize) -> Report {
    let span = t.end() - t.rows[0].angle;
    let n = ((span - 1e-6) / t.cycle).ceil().max(1.0) as usize;
    let cycles: Vec<Cycle> = (0..n).map(|k| t.cycle(k)).collect();
    let used: Vec<usize> = (0..n)
        .filter(|&k| cycles[k].complete && k + 1 >= from_cycle)
        .collect();
    let mut notes = Vec::new();
    if let Some(c) = cycles.iter().find(|c| !c.complete) {
        notes.push(format!(
            "cycle {} is not finished ({} of {} degrees): it is not in the statistics",
            c.cycle,
            (1e6 * (c.to - c.from)).round() / 1e6,
            t.cycle
        ));
    }
    let statistics = (!used.is_empty()).then(|| {
        let all = |name: &str, f: &dyn Fn(&Cycle) -> f64| {
            statistic(
                name,
                &used.iter().map(|&k| f(&cycles[k])).collect::<Vec<_>>(),
            )
        };
        Statistics {
            cycles: used.iter().map(|k| k + 1).collect(),
            quantities: vec![
                all("peak_pressure", &|c| c.peak_pressure),
                all("peak_angle", &|c| c.peak_angle - (c.from - t.rows[0].angle)),
                all("work", &|c| c.work),
                all("imep", &|c| c.imep.unwrap_or(0.0)),
                all("mass_at_tdc", &|c| c.mass_at_tdc),
                all("mass_in", &|c| c.mass_in),
                all("mass_out", &|c| c.mass_out),
                all("swirl_at_tdc", &|c| c.swirl_at_tdc),
                all("tumble_at_tdc", &|c| c.tumble_at_tdc),
                all("peak_tumble", &|c| c.peak_tumble.abs()),
                all("kinetic_at_tdc", &|c| c.kinetic_at_tdc),
            ],
            periodicity: match used[..] {
                [.., a, b] => {
                    let (ca, cb) = (t.curves(&[a]), t.curves(&[b]));
                    let p = |c: &Curves| c.values.iter().map(|v| v[PRESSURE].0).collect::<Vec<_>>();
                    let (pa, pb) = (p(&ca), p(&cb));
                    let (lo, hi) = (pb.iter())
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| {
                            (l.min(x), h.max(x))
                        });
                    let d = (pa.iter().zip(&pb)).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
                    (hi > lo).then_some(d / (hi - lo))
                }
                _ => None,
            },
        }
    });
    let (volume_min, volume_max) = t.volumes();
    Report {
        format_version: FORMAT_VERSION.into(),
        case: t.case.clone(),
        speed: t.speed,
        cycle_angle: t.cycle,
        from: t.rows[0].angle,
        to: t.end(),
        rows: t.rows.len(),
        volume_min,
        volume_max,
        cycles,
        closed_periods: t.closed_periods(),
        statistics,
        phase_means: Vec::new(),
        notes,
    }
}

/// `engine_cycles.csv` and the charts.
fn write_files(t: &Trace, r: &Report, out: &Path, files: &mut Vec<PathBuf>) -> Result<()> {
    let start = t.rows[0].angle;
    let used: Vec<usize> = (r.statistics.iter())
        .flat_map(|s| s.cycles.iter().map(|k| k - 1))
        .collect();
    let mean = (!used.is_empty()).then(|| t.curves(&used));
    if let Some(c) = &mean {
        let mut head = String::from("cycle_angle");
        for n in COLUMNS {
            let _ = write!(head, ",{n},{n}_deviation");
        }
        let mut text = crate::csvhead::Header::new("engine_cycles", &t.case, &head)
            .solve(crate::csvhead::Solve::Transient)
            .value(
                "cycles",
                format!("{:?}", used.iter().map(|k| k + 1).collect::<Vec<_>>()),
            )
            .text();
        for (a, v) in c.angles.iter().zip(&c.values) {
            let _ = write!(text, "{}", ((start + a) * 1e9).round() / 1e9);
            for (m, s) in v {
                let _ = write!(text, ",{m:e},{s:e}");
            }
            text.push('\n');
        }
        let f = out.join("engine_cycles.csv");
        std::fs::write(&f, text)?;
        files.push(f);
    }
    // the charts: the last four cycles over the angle of the first one, and
    // the mean with two at least
    let last: Vec<&Cycle> = r.cycles.iter().rev().take(4).rev().collect();
    let shift = |c: &Cycle| c.from - start;
    let parts: Vec<(String, Vec<Row>)> = (last.iter())
        .map(|c| {
            let mut p = t.part(c.from, c.to);
            for q in &mut p {
                q.angle -= shift(c);
            }
            (format!("cycle {}", c.cycle), p)
        })
        .collect();
    let chart =
        |file: &str, title: &str, xl: &str, yl: &str, x: Pick, y: Pick| -> Result<PathBuf> {
            let mut curves: Vec<(String, Vec<(f64, f64)>)> = (parts.iter())
                .map(|(n, p)| (n.clone(), p.iter().map(|r| (x(r), y(r))).collect()))
                .collect();
            if used.len() > 1
                && let Some(c) = &mean
            {
                let p = (c.angles.iter().zip(&c.values))
                    .map(|(a, v)| Row {
                        angle: start + a,
                        v: v.map(|q| q.0),
                        swept: v[VOLUME].0,
                        closed: false,
                    })
                    .map(|r| (x(&r), y(&r)))
                    .collect();
                curves.push((format!("mean of {}", used.len()), p));
            }
            save(
                out.join(file),
                &format!("{}: {title}", t.case),
                xl,
                yl,
                &curves,
            )
        };
    let theta = "crank angle (degrees)";
    files.push(chart(
        "engine_pressure.svg",
        "cylinder pressure",
        theta,
        "p (bar)",
        &|r| r.angle,
        &|r| 1e-5 * r.v[PRESSURE],
    )?);
    files.push(chart(
        "engine_pv.svg",
        "indicator diagram",
        "V (cm³)",
        "p (bar)",
        &|r| 1e6 * r.v[VOLUME],
        &|r| 1e-5 * r.v[PRESSURE],
    )?);
    files.push(chart(
        "engine_mass.svg",
        "mass in the cylinder",
        theta,
        "m (g)",
        &|r| r.angle,
        &|r| 1e3 * r.v[MASS],
    )?);
    // swirl and tumble of the last cycle
    if let Some((n, p)) = parts.last() {
        let one = |k: usize, l: &str| {
            (
                l.to_string(),
                p.iter().map(|r| (r.angle, r.v[k])).collect::<Vec<_>>(),
            )
        };
        files.push(save(
            out.join("engine_rotation.svg"),
            &format!("{}: swirl and tumble, {n}", t.case),
            theta,
            "ratio to the crank speed",
            &[
                one(SWIRL, "swirl"),
                one(TUMBLE, "tumble"),
                one(TUMBLE + 1, "cross tumble"),
            ],
        )?);
    }
    Ok(())
}

type Pick<'a> = &'a dyn Fn(&Row) -> f64;

fn save(
    file: PathBuf,
    title: &str,
    xl: &str,
    yl: &str,
    curves: &[(String, Vec<(f64, f64)>)],
) -> Result<PathBuf> {
    let series: Vec<plot::Series> = curves
        .iter()
        .map(|(l, p)| plot::Series {
            label: l,
            points: p,
            markers: false,
        })
        .collect();
    std::fs::write(&file, plot::chart(title, xl, yl, &series, false, false))?;
    Ok(file)
}

/// The angle as a part of a file name: `90`, `352.5`.
#[cfg(feature = "hdf5")]
fn angle_name(a: f64) -> String {
    format!("{}", (a * 1e6).round() / 1e6)
}

/// Averages the field files of the same crank angle over the cycles.
#[cfg(feature = "hdf5")]
fn phase_means(
    t: &Trace,
    o: &Options,
    out: &Path,
    report: &mut Report,
    files: &mut Vec<PathBuf>,
) -> Result<()> {
    use foehncraft_mesh::vtkhdf::{Attr, CellField, write_with};
    let list = match crate::series::fields(&o.run) {
        Ok(l) => l,
        Err(e) => {
            report.notes.push(format!("no phase averages: {e}"));
            return Ok(());
        }
    };
    let start = t.rows[0].angle;
    let mut groups: Vec<(f64, Vec<PathBuf>)> = Vec::new();
    for (time, file) in list {
        // (a series names files of its own folder only)
        let own = (file.strip_prefix(&o.run)).is_ok_and(|f| {
            f.components()
                .all(|c| matches!(c, std::path::Component::Normal(_)))
        });
        if !own {
            return Err(bad(format!(
                "series.json names {}, which is not in the folder of the run",
                file.display()
            )));
        }
        let a = t.start_angle + 6.0 * t.speed * time - start;
        let k = ((a + 1e-6) / t.cycle).floor();
        if k < 0.0 || (k as usize) + 1 < o.from_cycle {
            continue;
        }
        let phase = start + a - k * t.cycle;
        match (groups.iter_mut()).find(|(b, _)| (*b - phase).abs() < 1e-4) {
            Some((_, v)) => v.push(file),
            None => groups.push((phase, vec![file])),
        }
    }
    groups.sort_by(|a, b| a.0.total_cmp(&b.0));
    let single = groups.iter().filter(|g| g.1.len() < 2).count();
    if single > 0 {
        report.notes.push(format!(
            "{single} of {} crank angles have the fields of one cycle only: no phase average",
            groups.len()
        ));
    }
    for (phase, list) in groups.into_iter().filter(|g| g.1.len() > 1) {
        // the angle in the cycle, as `[engine] fields_angles` has it
        let phase = (1e6 * phase.rem_euclid(t.cycle)).round() / 1e6 % t.cycle;
        let read = |f: &Path| {
            foehncraft_mesh::format::vtkhdf::read_file(f, &Default::default())
                .map_err(|e| bad(format!("{}: {e}", f.display())))
        };
        let mesh = read(&list[0])?.mesh;
        let size = (mesh.points.iter().flatten()).fold(0.0f64, |m, x| m.max(x.abs()));
        let names = foehncraft_mesh::format::vtkhdf::cell_field_names(&list[0])
            .map_err(|e| bad(format!("{}: {e}", list[0].display())))?;
        let refs: Vec<&str> = names.iter().map(String::as_str).collect();
        let mut mean = vec![vec![0.0f64; mesh.n_cells]; names.len()];
        let mut square = mean.clone();
        for (k, f) in list.iter().enumerate() {
            let m = read(f)?.mesh;
            let same = m.n_cells == mesh.n_cells
                && m.points.len() == mesh.points.len()
                && (m.points.iter().zip(&mesh.points))
                    .all(|(a, b)| (0..3).all(|i| (a[i] - b[i]).abs() <= 1e-9 * size));
            if !same {
                return Err(bad(format!(
                    "{} and {} are both at {phase} degrees of the cycle but on different meshes",
                    list[0].display(),
                    f.display()
                )));
            }
            let v = foehncraft_mesh::format::vtkhdf::read_cell_fields(f, &refs)
                .map_err(|e| bad(format!("{}: {e}", f.display())))?;
            // (Welford's update of the mean and of the sum of squares)
            for ((m, s), x) in mean.iter_mut().zip(&mut square).zip(&v) {
                for ((m, s), &x) in m.iter_mut().zip(s.iter_mut()).zip(x) {
                    let d = x - *m;
                    *m += d / (k + 1) as f64;
                    *s += d * (x - *m);
                }
            }
        }
        for s in square.iter_mut().flatten() {
            *s = (s.max(0.0) / list.len() as f64).sqrt();
        }
        let vel: Vec<usize> = ["velocity_x", "velocity_y", "velocity_z"]
            .iter()
            .filter_map(|n| names.iter().position(|m| m == n))
            .collect();
        let half = |f: &[Vec<f64>]| -> Vec<f64> {
            (0..mesh.n_cells)
                .map(|c| 0.5 * vel.iter().map(|&i| f[i][c] * f[i][c]).sum::<f64>())
                .collect()
        };
        let cyclic = half(&square);
        let largest = |v: &[f64]| v.iter().fold(0.0f64, |m, &x| m.max(x));
        let share = largest(&cyclic) / largest(&half(&mean)).max(f64::MIN_POSITIVE);
        let rms: Vec<String> = names.iter().map(|n| format!("{n}_rms")).collect();
        let mut fields: Vec<CellField> = (names.iter().zip(&mean))
            .chain(rms.iter().zip(&square))
            .map(|(name, values)| CellField { name, values })
            .collect();
        fields.push(CellField {
            name: "cyclic_energy",
            values: &cyclic,
        });
        let name = format!("fields_mean_{}.vtkhdf", angle_name(phase));
        let file = out.join(&name);
        write_with(
            &file,
            &mesh,
            &fields,
            &[
                ("foehncraft_format", Attr::Str("foehncraft-phase-mean")),
                ("foehncraft_version", Attr::Str(foehncraft_core::VERSION)),
                ("case", Attr::Str(&t.case)),
                ("crank_angle", Attr::F64(phase)),
                ("cycles", Attr::U64(list.len() as u64)),
            ],
        )?;
        files.push(file);
        report.phase_means.push(PhaseMean {
            angle: phase,
            files: (list.iter())
                .map(|f| f.strip_prefix(&o.run).unwrap_or(f).display().to_string())
                .collect(),
            mean: name,
            cyclic_share: share,
        });
    }
    Ok(())
}

#[cfg(not(feature = "hdf5"))]
fn phase_means(
    _: &Trace,
    _: &Options,
    _: &Path,
    report: &mut Report,
    _: &mut Vec<PathBuf>,
) -> Result<()> {
    (report.notes).push("no phase averages: this build reads no field files (HDF5)".into());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An `engine.csv` with the values `f(θ)` = (V, p, m, swirl, tumble,
    /// closed) at every `step` degrees from `from` to `to`.
    fn table(
        (from, to, step): (f64, f64, f64),
        f: impl Fn(f64) -> (f64, f64, f64, f64, f64, bool),
    ) -> String {
        let head = "step,time,crank_angle,volume,pressure,mass,temperature,kinetic_energy,\
                    turbulent_energy,swirl_ratio,tumble_ratio,cross_tumble_ratio,closed";
        let mut t = crate::csvhead::Header::new("engine", "made", head)
            .value("engine_speed", "1200.0".into())
            .value("start_angle", crate::csvhead::toml_float(from))
            .value("cycle_angle", "720.0".into())
            .text();
        let n = ((to - from) / step).round() as usize;
        for i in 0..=n {
            let a = from + i as f64 * step;
            let (v, p, m, s, u, c) = f(a);
            let _ = writeln!(
                t,
                "{i},{:e},{a},{v:e},{p:e},{m:e},300,1e-3,0,{s},{u},0,{}",
                (a - from) / 7200.0,
                u8::from(c)
            );
        }
        t
    }

    /// V(θ) with the smallest volume at 0 and 360 degrees: 50 to 550 cm³.
    fn volume(a: f64) -> f64 {
        1e-6 * (300.0 - 250.0 * a.to_radians().cos())
    }

    /// Two cycles whose pressure is constant in every stroke: the work is
    /// that of the rectangle in the p-V diagram, exactly; the strokes, the
    /// displaced volume and the statistics follow.
    #[test]
    fn work_and_statistics_of_a_made_trace_are_exact() {
        // 4 bar in the expansion of the first cycle, 6 bar in the second
        let t = table((180.0, 1620.0, 1.0), |a| {
            let c = a - 180.0;
            let expansion = (180.0..360.0).contains(&(c % 720.0));
            let p = match (expansion, c < 720.0) {
                (true, true) => 4e5,
                (true, false) => 6e5,
                _ => 1e5,
            };
            (volume(a), p, 1e-3, 0.0, 0.0, false)
        });
        let r = of_trace(&parse(&t).unwrap(), 1);
        assert_eq!(r.cycles.len(), 2);
        assert!(r.cycles.iter().all(|c| c.complete && c.strokes.len() == 4));
        // the jumps of the pressure lie at the turning points, where the
        // volume changes by 250 cm³ (1 − cos 1°)/2 in one step: the only
        // error of the trapezoidal rule
        let edge = 250e-6 * (1.0 - 1f64.to_radians().cos());
        for (c, dp) in r.cycles.iter().zip([3e5, 5e5]) {
            let exact = dp * 500e-6;
            assert!((c.work - exact).abs() <= 1.01 * dp * edge, "{}", c.work);
            let imep = c.imep.unwrap();
            assert!((imep - dp).abs() <= 1e-3 * dp, "{imep}");
            assert!((c.strokes[0].to - (c.from + 180.0)).abs() < 1e-9);
            let sum: f64 = c.strokes.iter().map(|s| s.work).sum();
            assert!((sum - c.work).abs() < 1e-12);
        }
        let s = r.statistics.unwrap();
        assert_eq!(s.cycles, [1, 2]);
        let q = |n: &str| s.quantities.iter().find(|q| q.quantity == n).unwrap();
        let peak = q("peak_pressure");
        assert_eq!(peak.mean, 5e5);
        assert!((peak.deviation.unwrap() - 2f64.sqrt() * 1e5).abs() < 1e-6);
        // Student's t of one degree of freedom, 12.706
        assert!((peak.confidence.unwrap() - 12.706 * 1e5).abs() < 100.0);
        // 2 bar of 5 bar
        assert!((s.periodicity.unwrap() - 0.4).abs() < 1e-9);
    }

    /// The cells at the valve that count as the cylinder only while the
    /// valve is open are no work and no stroke: 4 cm³ of them change neither
    /// (the volume of 500 cm³ without them is known at every angle).
    #[test]
    fn the_jump_of_the_volume_at_a_valve_is_no_work() {
        let made = |jump: f64| {
            let t = table((180.0, 900.0, 1.0), |a| {
                let closed = a > 200.0 && a <= 540.0;
                let (v, p) = (
                    if closed { 0.0 } else { jump },
                    if a <= 200.0 { 3e5 } else { 1e5 },
                );
                (volume(a) + v, p, 1e-3, 0.0, 0.0, closed)
            });
            of_trace(&parse(&t).unwrap(), 1).cycles.remove(0)
        };
        let (with, without) = (made(4e-6), made(0.0));
        assert_eq!(with.strokes.len(), 4);
        // second differences of the volume over one degree, 250 cm³ (1°)²
        let small = 3e5 * 2.0 * 250e-6 * 1f64.to_radians().powi(2);
        assert!(
            (with.work - without.work).abs() < small,
            "{} {}",
            with.work,
            without.work
        );
        // with the jump booked as work the two would differ by 0.4 J
        assert!(small < 0.1);
        assert!((with.imep.unwrap() / without.imep.unwrap() - 1.0).abs() < 2e-2);
    }

    /// A closed period on p V^1.3 = const gives the exponent, the trapped
    /// mass and the largest pressure; the mass that comes in and goes out is
    /// counted while the valve is open; a cycle that is not finished stays
    /// out of the statistics.
    #[test]
    fn closed_periods_give_the_exponent_and_the_trapped_mass() {
        let t = table((180.0, 1000.0, 0.5), |a| {
            let closed = (200.5..540.0).contains(&a);
            let v = volume(a);
            let p = if closed {
                1e5 * (volume(200.0) / v).powf(1.3)
            } else {
                1e5
            };
            // 1 g leaves linearly from 540 to 640 degrees, and comes back
            // from 740 to 840
            let m = 2e-3 - 1e-5 * (a.clamp(540.0, 640.0) - 540.0)
                + 1e-5 * (a.clamp(740.0, 840.0) - 740.0);
            (v, p, m, 0.5, if a == 360.0 { -2.0 } else { 1.0 }, closed)
        });
        let r = of_trace(&parse(&t).unwrap(), 1);
        assert_eq!(r.closed_periods.len(), 1);
        let c = &r.closed_periods[0];
        assert_eq!((c.from, c.to), (200.0, 539.5));
        assert!((c.compression_exponent.unwrap() - 1.3).abs() < 1e-10);
        assert!((c.expansion_exponent.unwrap() - 1.3).abs() < 1e-10);
        assert_eq!((c.trapped_mass, c.mass_change), (2e-3, 0.0));
        assert_eq!(c.peak_angle, 360.0);
        let one = &r.cycles[0];
        assert!((one.mass_out - 1e-3).abs() < 1e-12, "{}", one.mass_out);
        assert!((one.mass_in - 1e-3).abs() < 1e-12, "{}", one.mass_in);
        assert_eq!((one.peak_tumble, one.peak_tumble_angle), (-2.0, 360.0));
        assert!(!r.cycles[1].complete && r.cycles[1].imep.is_none());
        let s = r.statistics.unwrap();
        assert_eq!(s.cycles, [1]);
        assert!(s.periodicity.is_none() && s.quantities[0].deviation.is_none());
        assert_eq!(r.notes.len(), 1);
    }

    /// Every broken table ends in ENG003.
    #[test]
    fn broken_tables_are_refused() {
        let good = table((0.0, 720.0, 90.0), |a| {
            (volume(a), 1e5, 1e-3, 0.0, 0.0, false)
        });
        assert!(parse(&good).is_ok());
        let cut = |n: usize| good.lines().take(n).collect::<Vec<_>>().join("\n");
        let lines = good.lines().count();
        for (what, t) in [
            ("empty", String::new()),
            ("no comment lines", good.replace('#', "")),
            (
                "another table",
                good.replace("foehncraft-engine", "foehncraft-heat"),
            ),
            ("no speed", good.replace("engine_speed", "speed")),
            ("a speed of zero", good.replace("= 1200.0", "= 0.0")),
            ("no volume", good.replace(",volume,", ",size,")),
            ("no row", cut(lines - 9)),
            ("one row", cut(lines - 8)),
            ("a word", good.replace(",300,", ",hot,")),
            ("a negative volume", good.replace(",90,", ",90,-")),
            ("the angle goes back", good.replace(",180,", ",80,")),
            ("no end of cycles", good.replace(",720,", ",1e300,")),
        ] {
            let e = parse(&t).expect_err(what);
            assert_eq!(diag::of_error(&e).code, "ENG003", "{what}: {e:#}");
        }
    }
}
