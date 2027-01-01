//! One way to measure the liquid of both solvers: spread, height, volume.

use super::Result;
use super::file::Plan;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::Path;

/// A piece of liquid: a particle, or the liquid of a cell.
#[derive(Debug, Clone, Copy)]
pub struct Piece {
    /// Its middle (m).
    pub x: [f64; 3],
    /// Its volume (m³; in 2D m² per metre).
    pub volume: f64,
    /// The side of the box it is spread over (m).
    pub side: f64,
}

/// The liquid at one time.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Row {
    /// Time (s).
    pub time: f64,
    /// The integral of the flows of the file (kg; in 2D per metre).
    pub asked: f64,
    /// Liquid that came out of the nozzles (kg).
    pub poured: f64,
    /// Liquid that left the region (kg).
    pub left: f64,
    /// Liquid in the region, without that in the nozzles (m³).
    pub volume: f64,
    /// Area of the target that is covered (m²; in 2D m).
    pub area: f64,
    /// Radius of the circle of that area (m; in 2D half the length).
    pub radius: f64,
    /// The covered part from its lower to its upper corner (m).
    pub lower: [f64; 2],
    /// See `lower`.
    pub upper: [f64; 2],
    /// The thickest place of the liquid on the target, without what stands
    /// below a nozzle that pours, and without a thread that still hangs
    /// there (m).
    pub height: f64,
    /// The mean thickness there (m).
    pub mean_height: f64,
    /// Force of the liquid on the target, down (N; mean since the row before).
    pub load: f64,
}

/// Measures the liquid at a time. Every piece is spread over its box into
/// columns as wide as the resolution. A column is covered when it holds
/// liquid half the resolution thick and some of it lies on the target.
pub fn measure(plan: &Plan, t: f64, pieces: &[Piece]) -> Row {
    let p = &plan.file.pour;
    let (h, planar, up) = (p.resolution, p.dimension == 2, plan.up);
    let [lo, hi] = p.region;
    let n = [0, 1].map(|d| {
        if d < up {
            (((hi[d] - lo[d]) / h).round() as usize).max(1)
        } else {
            1
        }
    });
    let w = [0, 1].map(|d| {
        if d < up {
            (hi[d] - lo[d]) / n[d] as f64
        } else {
            1.0
        }
    });
    let mut column = vec![0.0; n[0] * n[1]];
    let mut wet = vec![false; n[0] * n[1]];
    let mut volume = 0.0;
    for q in pieces {
        volume += q.volume;
        let on = plan.target.distance(q.x) < 0.5 * q.side + 0.75 * h;
        // the share of the box in every column of one direction
        let share = |d: usize| -> Vec<(usize, f64)> {
            if d >= up {
                return vec![(0, 1.0)];
            }
            let (a, b) = (q.x[d] - 0.5 * q.side - lo[d], q.x[d] + 0.5 * q.side - lo[d]);
            let first = (a / w[d]).floor().max(0.0) as usize;
            let last = ((b / w[d]).ceil().max(0.0) as usize).min(n[d]);
            (first..last)
                .map(|i| {
                    let (l, r) = (i as f64 * w[d], (i + 1) as f64 * w[d]);
                    (i, ((b.min(r) - a.max(l)) / q.side).max(0.0))
                })
                .collect()
        };
        for (i, a) in share(0) {
            for (j, b) in share(1) {
                let k = i * n[1] + j;
                column[k] += a * b * q.volume;
                wet[k] |= on
                    && a * b
                        > 0.25
                            * (w[0] / q.side).min(1.0)
                            * if planar {
                                1.0
                            } else {
                                (w[1] / q.side).min(1.0)
                            };
            }
        }
    }
    let one = w[0] * w[1];
    // the columns below a nozzle that pours, or did while the last of it fell
    let fall = {
        let top = plan
            .mouths
            .iter()
            .map(|m| m.way.at(t)[up])
            .fold(lo[up], f64::max);
        2.0 * (2.0 * (top - lo[up]) / -plan.gravity[up]).sqrt()
    };
    // and those where a thread still hangs, more than half the way up to the
    // nozzle: in a thick liquid it needs longer
    let pours: Vec<_> = (plan.mouths.iter())
        .filter(|m| m.rate.sum(t) > 0.0)
        .map(|m| {
            let at = m.way.at(t);
            let flows = m.rate.sum(t) > m.rate.sum((t - fall).max(0.0));
            let most = if flows {
                0.0
            } else {
                0.5 * plan.target.distance(at)
            };
            (m, at, most)
        })
        .collect();
    let stream = |x: [f64; 3], thick: f64| {
        (pours.iter()).any(|(m, at, most)| thick > *most && m.inside(*at, x, planar) > -2.0 * h)
    };
    let mut out = Row {
        time: t,
        asked: plan.asked(t),
        volume,
        ..Row::default()
    };
    let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    let (mut free, mut lies) = (0.0, 0.0);
    for i in 0..n[0] {
        for j in 0..n[1] {
            let k = i * n[1] + j;
            let thick = column[k] / one;
            if !wet[k] || thick < 0.5 * h {
                continue;
            }
            out.area += one;
            let x = [
                lo[0] + (i as f64 + 0.5) * w[0],
                lo[1] + (j as f64 + 0.5) * w[1],
            ];
            for (d, x) in x.iter().enumerate().take(up) {
                low[d] = low[d].min(x - 0.5 * w[d]);
                high[d] = high[d].max(x + 0.5 * w[d]);
            }
            if !stream([x[0], if planar { 0.0 } else { x[1] }, 0.0], thick) {
                free += one;
                lies += column[k];
                out.height = out.height.max(thick);
            }
        }
    }
    for d in 0..2 {
        if low[d] <= high[d] {
            (out.lower[d], out.upper[d]) = (low[d], high[d]);
        }
    }
    out.radius = if planar {
        0.5 * out.area
    } else {
        (out.area / std::f64::consts::PI).sqrt()
    };
    if free > 0.0 {
        out.mean_height = lies / free;
    }
    out
}

/// The times and the files of a kind (`particles`, `fields`) of a run.
pub fn frames(dir: &Path, kind: &str) -> Result<Vec<(f64, std::path::PathBuf)>> {
    let path = dir.join("series.json");
    let no = |e: &dyn std::fmt::Display| super::error(format!("{}: {e}", path.display()));
    let text = std::fs::read_to_string(&path).map_err(|e| no(&e))?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| no(&e))?;
    Ok((v["entries"].as_array().into_iter().flatten())
        .filter_map(|e| Some((e["time"].as_f64()?, dir.join(e["files"][kind].as_str()?))))
        .collect())
}

/// The columns of a table of a run.
pub struct Columns {
    names: Vec<String>,
    rows: Vec<Vec<f64>>,
}

impl Columns {
    /// Reads a CSV file with a line of names.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| super::error(format!("{}: {e}", path.display())))?;
        let mut lines = text.lines().filter(|l| !l.starts_with('#'));
        let split = |l: &str| {
            l.split(',')
                .map(|s| s.trim().to_string())
                .collect::<Vec<_>>()
        };
        let names = lines.next().map(split).unwrap_or_default();
        let value = |s: String| s.parse().unwrap_or(f64::NAN);
        let rows = lines
            .map(|l| split(l).into_iter().map(value).collect::<Vec<f64>>())
            .filter(|r: &Vec<f64>| r.len() == names.len())
            .collect();
        Ok(Self { names, rows })
    }

    fn at(&self, name: &str) -> Result<usize> {
        (self.names.iter().position(|n| n == name)).ok_or_else(|| {
            super::error(format!(
                "no column `{name}`; there are {}",
                self.names.join(", ")
            ))
        })
    }

    /// The value of a column in the last row until a time.
    pub fn until(&self, name: &str, t: f64) -> Result<f64> {
        let (k, time) = (self.at(name)?, self.at("time")?);
        let row = self
            .rows
            .iter()
            .rev()
            .find(|r| r[time] <= t * (1.0 + 1e-9) + 1e-12);
        Ok(row.or(self.rows.first()).map_or(0.0, |r| r[k]))
    }

    /// Its integral until a time, each row standing for the step before it.
    pub fn sum(&self, name: &str, t: f64) -> Result<f64> {
        let (k, time) = (self.at(name)?, self.at("time")?);
        let (mut out, mut before) = (0.0, 0.0);
        for r in &self.rows {
            if r[time] > t * (1.0 + 1e-9) + 1e-12 {
                break;
            }
            out += r[k] * (r[time] - before);
            before = r[time];
        }
        Ok(out)
    }

    /// Its mean over the rows after `a` until `b`.
    pub fn mean(&self, name: &str, a: f64, b: f64) -> Result<f64> {
        let (k, time) = (self.at(name)?, self.at("time")?);
        let end = b * (1.0 + 1e-9) + 1e-12;
        let v: Vec<f64> = (self.rows.iter())
            .filter(|r| r[time] > a && r[time] <= end)
            .map(|r| r[k])
            .collect();
        Ok(if v.is_empty() {
            0.0
        } else {
            v.iter().sum::<f64>() / v.len() as f64
        })
    }
}
