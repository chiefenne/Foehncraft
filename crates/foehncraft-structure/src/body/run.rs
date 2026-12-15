//! A run of bodies without flow (RV1): the body case file, its outer time
//! loop, the CSV history, the result and the restart file.
//!
//! ```toml
//! [run]
//! name = "pop_off"
//! end_time = 0.05      # s
//! step = 1e-4          # outer step (the flow step from RV2 on)
//! output_every = 1     # CSV row every so many steps
//!
//! [[bodies]]
//! name = "plate"
//! mass = 2.0
//! lift = [0.0, 0.01]
//! [bodies.load]
//! pressure = "2e6 * t"   # Pa, an expression of x, v, t
//! area = 0.01
//! [[bodies.springs]]
//! name = "main"
//! type = "linear"
//! k = 1e5
//! preload = 500.0
//! ```
//!
//! `[constants]` and `[tables]` are those of a flow case; the caller
//! compiles the expressions with them.

use super::{Body, BodySection, Event, Mode, State, no_flow};
use crate::{Error, codes};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Format of `result.json`.
pub const RESULT_FORMAT: &str = "foehncraft.body-result";
/// Format of `restart.json`.
pub const RESTART_FORMAT: &str = "foehncraft.body-restart";
/// Version of both.
pub const VERSION: u32 = 1;

fn bad(key: &str, msg: impl std::fmt::Display) -> Error {
    Error::new(codes::BODY, format!("{key}: {msg}"))
}

fn one() -> u64 {
    1
}

/// `[run]` of a body case.
#[derive(Debug, Clone, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RunKeys {
    /// Name (default: the file name).
    #[serde(default)]
    pub name: Option<String>,
    /// End time (s).
    pub end_time: f64,
    /// Outer step (s).
    pub step: f64,
    /// A CSV row every so many steps (default 1).
    #[serde(default = "one")]
    pub output_every: u64,
}

/// A body case file.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    /// `[run]`.
    pub run: RunKeys,
    /// `[constants]`, raw (compiled by the caller).
    #[serde(default)]
    pub constants: toml::Table,
    /// `[tables]`, raw.
    #[serde(default)]
    pub tables: toml::Table,
    /// `[[bodies]]`.
    #[serde(default)]
    pub bodies: Vec<BodySection>,
}

impl Case {
    /// Reads a case from TOML text.
    pub fn from_toml(text: &str) -> Result<Self, Error> {
        let c: Case = toml::from_str(text).map_err(|e| bad("case", e.message()))?;
        if c.bodies.is_empty() {
            return Err(bad("bodies", "a body case needs at least one [[bodies]]"));
        }
        let r = &c.run;
        if !(r.step.is_finite() && r.step > 0.0 && r.end_time.is_finite() && r.end_time > 0.0) {
            return Err(bad("run", "`step` and `end_time` must be positive"));
        }
        if r.output_every == 0 {
            return Err(bad("run.output_every", "must be at least 1"));
        }
        let mut names: Vec<&str> = c.bodies.iter().map(|b| b.name.as_str()).collect();
        names.sort_unstable();
        if names.windows(2).any(|w| w[0] == w[1]) {
            return Err(bad("bodies", "two bodies have the same name"));
        }
        Ok(c)
    }
}

/// The restart file of a body run.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Restart {
    /// [`RESTART_FORMAT`].
    pub format: String,
    /// [`VERSION`].
    pub version: u32,
    /// Outer steps done.
    pub steps: u64,
    /// The state of each body, by name.
    pub bodies: Vec<(String, State)>,
}

/// The history of one body.
#[derive(Debug, Clone, Default)]
pub struct History {
    /// CSV text.
    pub csv: String,
    /// Events.
    pub events: Vec<Event>,
    /// Largest lift.
    pub max_lift: f64,
    /// Largest |velocity|.
    pub max_speed: f64,
    /// Largest |ledger defect| over the run, relative to the largest work.
    pub ledger_defect: f64,
    largest_work: f64,
    largest_defect: f64,
}

/// The CSV header of a body history.
pub const CSV_HEADER: &str = "time,lift,velocity,acceleration,load,spring,damper,expression,friction,gravity,mode,impacts,kinetic,work_load,work_spring,work_damper,work_friction,impact_loss,ledger_defect\n";

impl History {
    fn row(&mut self, b: &Body) {
        let s = &b.state;
        let f = b.forces(&no_flow);
        let l = &s.ledger;
        let ke = b.kinetic();
        let defect = l.defect(ke);
        let mode = match s.mode {
            Mode::Free => "free",
            Mode::Seated => "seated",
            Mode::AtStop => "at-stop",
            Mode::Stuck => "stuck",
        };
        self.csv.push_str(&format!(
            "{:.9e},{:.12e},{:.12e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{mode},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.3e}\n",
            s.time,
            s.lift,
            s.velocity,
            f.acceleration,
            f.load,
            f.spring,
            f.damper,
            f.expression,
            f.friction,
            f.gravity,
            s.impacts,
            ke,
            l.load,
            l.spring,
            l.damper,
            l.friction,
            l.impact,
            defect,
        ));
        self.max_lift = self.max_lift.max(s.lift);
        self.max_speed = self.max_speed.max(s.velocity.abs());
        let w = [
            l.load,
            l.gravity,
            l.spring,
            l.damper,
            l.expression,
            l.friction,
            l.impact,
            ke,
        ]
        .iter()
        .fold(0.0f64, |a, v| a.max(v.abs()));
        self.largest_work = self.largest_work.max(w);
        self.largest_defect = self.largest_defect.max(defect.abs());
        self.ledger_defect = if self.largest_work > 0.0 {
            self.largest_defect / self.largest_work
        } else {
            0.0
        };
    }
}

/// The result of a run.
#[derive(Debug, Clone)]
pub struct Outcome {
    /// The bodies at the end.
    pub bodies: Vec<Body>,
    /// Their histories.
    pub histories: Vec<History>,
    /// Outer steps done in all (with the restart's).
    pub steps: u64,
}

impl Outcome {
    /// The restart file.
    pub fn restart(&self) -> Restart {
        Restart {
            format: RESTART_FORMAT.into(),
            version: VERSION,
            steps: self.steps,
            bodies: self
                .bodies
                .iter()
                .map(|b| (b.name.clone(), b.state))
                .collect(),
        }
    }

    /// `result.json`.
    pub fn to_json(&self, name: &str) -> Value {
        let bodies: Vec<Value> = self
            .bodies
            .iter()
            .zip(&self.histories)
            .map(|(b, h)| {
                let first = |k: &str| {
                    h.events
                        .iter()
                        .find(|e| e.kind == k)
                        .map_or(Value::Null, |e| json!(e.time))
                };
                let s = &b.state;
                json!({
                    "name": b.name,
                    "seat": b.seat,
                    "stop": b.stop,
                    "stop_given": b.stop_given,
                    "spring_block": b.law.block().map(|x| b.seat + x),
                    "max_step": b.max_step,
                    "end": {
                        "time": s.time,
                        "lift": s.lift,
                        "velocity": s.velocity,
                        "mode": s.mode,
                        "latched": s.latched,
                        "impacts": s.impacts,
                    },
                    "max_lift": h.max_lift,
                    "max_speed": h.max_speed,
                    "first_lift_off": first("lift-off"),
                    "first_stop_impact": first("stop-impact"),
                    "ledger": s.ledger,
                    "kinetic": b.kinetic(),
                    "ledger_defect_relative": h.ledger_defect,
                    "events": h.events,
                })
            })
            .collect();
        json!({
            "format": RESULT_FORMAT,
            "version": VERSION,
            "name": name,
            "steps": self.steps,
            "bodies": bodies,
        })
    }
}

/// Runs the bodies of a case to `run.end_time`, from the start or from a
/// restart file. `compile` compiles the expressions.
pub fn run(
    case: &Case,
    compile: &super::spring::Compiler<'_>,
    restart: Option<&Restart>,
) -> Result<Outcome, Error> {
    let mut bodies = case
        .bodies
        .iter()
        .map(|s| Body::build(s, compile))
        .collect::<Result<Vec<_>, _>>()?;
    let mut steps = 0u64;
    if let Some(r) = restart {
        if r.format != RESTART_FORMAT || r.version != VERSION {
            return Err(bad(
                "restart",
                format!("not a body restart file of version {VERSION}"),
            ));
        }
        for b in &mut bodies {
            let s = r
                .bodies
                .iter()
                .find(|(n, _)| *n == b.name)
                .ok_or_else(|| bad("restart", format!("no state of body `{}`", b.name)))?;
            b.state = s.1;
        }
        steps = r.steps;
    }
    let mut hist: Vec<History> = bodies
        .iter()
        .map(|_| History {
            csv: CSV_HEADER.into(),
            ..Default::default()
        })
        .collect();
    for (b, h) in bodies.iter().zip(&mut hist) {
        h.row(b);
    }
    let dt = case.run.step;
    let end = case.run.end_time;
    // the outer steps: time = steps * dt, never accumulated
    while (steps as f64) * dt < end * (1.0 - 1e-12) {
        steps += 1;
        let t_new = steps as f64 * dt;
        for (b, h) in bodies.iter_mut().zip(&mut hist) {
            let step = t_new - b.state.time;
            b.advance(step, &no_flow, &mut h.events);
            b.state.time = t_new;
            if steps.is_multiple_of(case.run.output_every) {
                h.row(b);
            }
        }
    }
    Ok(Outcome {
        bodies,
        histories: hist,
        steps,
    })
}

/// The spring curve of a body: lift, force of the elastic elements and the
/// expressions (at rest, time 0), stiffness, from the seat to the stop in
/// `points` points.
pub fn spring_curve(b: &Body, points: usize) -> Vec<[f64; 3]> {
    let n = points.max(2);
    let span = b.stop - b.seat;
    let force = |s: f64| {
        let f = b.law.forces(s, 0.0, 0.0);
        f.spring + f.expression
    };
    (0..n)
        .map(|i| {
            let s = span * i as f64 / (n - 1) as f64;
            let h = 1e-7 * span;
            let f = force(s);
            let (a, c) = ((s - h).max(0.0), (s + h).min(span));
            let k = (force(c) - force(a)) / (c - a);
            [b.seat + s, f, k]
        })
        .collect()
}
