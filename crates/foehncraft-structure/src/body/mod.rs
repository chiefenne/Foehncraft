//! A rigid body with one degree of freedom moved by a force: the core of
//! the bodies moved by the flow (MS2 of the moving solids plan, stage RV1
//! of the relief valve plan, D288 elements).
//!
//! The body translates along an axis (lift `x`, m) or turns about a hinge
//! (angle `x`, rad) between its seat and its stop:
//!
//! `m x'' = F_load(x, v, t) + F_gravity(x) - F_spring(x) - c v - F_expr(x, v, t) - F_friction`
//!
//! with the [spring library](spring), impacts on seat and stop with a
//! restitution coefficient, an optional latch that keeps the body open
//! once it passed a lift, Coulomb friction that sticks, and a work ledger
//! (every force's work and the impact losses close the kinetic energy).
//! The body is integrated with the classical Runge-Kutta method in
//! sub-steps of an outer step (the flow step later, RV2); every event
//! (impact, lift-off, stick, slip) is located inside its sub-step by
//! bisection, so a pop-off happens at the time the force passes the
//! preload, not at the next step.
//!
//! ```toml
//! [[bodies]]
//! name = "relief_plate"
//! axis = [0.0, 1.0, 0.0]
//! mass = 4.0
//! lift = [0.0, 0.08]          # seat, stop (m)
//! restitution = 0.3
//!
//! [[bodies.springs]]
//! name = "main"
//! type = "linear"
//! k = 2.0e5
//! preload = 1.5e4
//!
//! [[bodies.springs]]
//! name = "cone"
//! type = "conical"
//! wire = 0.008
//! diameters = [0.06, 0.12]
//! coils = 5
//! shear_modulus = 79.3e9
//! pitch_gap = 0.006
//! gap = 0.02                  # touches after 2 cm lift
//!
//! [bodies.spring_law]
//! parallel = ["main", "cone"]
//! ```

pub mod spring;

use crate::{Error, codes};
use serde::{Deserialize, Serialize};
use spring::{Compiler, ElementSection, ForceFn, Law, SpringLaw};

fn bad(key: &str, msg: impl std::fmt::Display) -> Error {
    Error::new(codes::BODY, format!("{key}: {msg}"))
}

/// `start` of a body.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct StartKeys {
    /// Lift (m or rad; default: the seat).
    #[serde(default)]
    pub lift: Option<f64>,
    /// Velocity (default 0).
    #[serde(default)]
    pub velocity: f64,
}

/// `[bodies.load]`: a load given by the case (the flow adds its own from
/// RV2 on).
#[derive(Debug, Clone, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LoadKeys {
    /// Force (N, or N·m for a hinged body), an expression of x, v, t.
    #[serde(default)]
    pub force: Option<spring::ForceKey>,
    /// Pressure difference across the body (Pa), an expression of x, v, t.
    #[serde(default)]
    pub pressure: Option<spring::ForceKey>,
    /// Area the pressure acts on (m², per metre depth in 2D).
    #[serde(default)]
    pub area: Option<f64>,
    /// Lever arm of the pressure force about the hinge (m, rotation only).
    #[serde(default)]
    pub arm: Option<f64>,
}

/// `[[bodies]]`.
#[derive(Debug, Clone, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct BodySection {
    /// Name.
    pub name: String,
    /// The wall boundary that moves with the body (used by the flow from
    /// RV2 on).
    #[serde(default)]
    pub boundary: Option<String>,
    /// `translation` (default) or `rotation`.
    #[serde(default)]
    pub motion: Option<String>,
    /// Direction of opening (translation) or hinge axis (rotation; the
    /// angle opens right-handed about it).
    #[serde(default)]
    pub axis: Option<[f64; 3]>,
    /// A point on the hinge axis (rotation).
    #[serde(default)]
    pub hinge: Option<[f64; 3]>,
    /// Centre of mass at the seat (rotation with gravity).
    #[serde(default)]
    pub center_of_mass: Option<[f64; 3]>,
    /// Mass (kg; per metre depth in 2D).
    #[serde(default)]
    pub mass: Option<f64>,
    /// Moment of inertia about the hinge (kg·m², rotation).
    #[serde(default)]
    pub inertia: Option<f64>,
    /// Seat and stop (m or rad).
    pub lift: [f64; 2],
    /// Restitution coefficient of the impacts, 0 to 1 (default 0).
    #[serde(default)]
    pub restitution: Option<f64>,
    /// Restitution on the stop (default: `restitution`).
    #[serde(default)]
    pub stop_restitution: Option<f64>,
    /// Once the body passes this lift it stays at or above it (a catch).
    #[serde(default)]
    pub latch_lift: Option<f64>,
    /// Gravity vector (m/s², default none).
    #[serde(default)]
    pub gravity: Option<[f64; 3]>,
    /// Largest sub-step of the body (s; default from its stiffness and
    /// damping).
    #[serde(default)]
    pub max_step: Option<f64>,
    /// The state at the start.
    #[serde(default)]
    pub start: StartKeys,
    /// The elements of the spring law.
    #[serde(default)]
    pub springs: Vec<ElementSection>,
    /// How the elements combine (default: all in parallel).
    #[serde(default)]
    pub spring_law: Option<Law>,
    /// A load given by the case.
    #[serde(default)]
    pub load: Option<LoadKeys>,
}

/// How a body is held at the moment.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Mode {
    /// Moving freely between the bounds.
    #[default]
    Free,
    /// At rest on the seat (or on the latch).
    Seated,
    /// At rest on the stop.
    AtStop,
    /// Held by static friction.
    Stuck,
}

/// The work ledger of a body (J, or J for a hinged body too).
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq)]
pub struct Ledger {
    /// Kinetic energy at the start.
    pub kinetic_start: f64,
    /// Work of the load (case load and flow).
    pub load: f64,
    /// Work of gravity.
    pub gravity: f64,
    /// Work of the elastic springs (negative when they are compressed).
    pub spring: f64,
    /// Work of the dampers (negative).
    pub damper: f64,
    /// Work of the expression elements.
    pub expression: f64,
    /// Work of the friction (negative).
    pub friction: f64,
    /// Energy lost in impacts (positive).
    pub impact: f64,
}

impl Ledger {
    /// Kinetic energy now minus what the works and losses give: zero up to
    /// round-off and the integration error.
    pub fn defect(&self, kinetic: f64) -> f64 {
        kinetic
            - self.kinetic_start
            - (self.load
                + self.gravity
                + self.spring
                + self.damper
                + self.expression
                + self.friction)
            + self.impact
    }
}

/// The state of a body (written to the restart file as it is).
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, PartialEq)]
pub struct State {
    /// Time (s).
    pub time: f64,
    /// Lift (m or rad).
    pub lift: f64,
    /// Velocity.
    pub velocity: f64,
    /// How it is held.
    pub mode: Mode,
    /// True once the latch caught it.
    pub latched: bool,
    /// Number of impacts.
    pub impacts: u64,
    /// The work ledger.
    pub ledger: Ledger,
}

/// One event of a body.
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Event {
    /// Time (s).
    pub time: f64,
    /// `lift-off`, `seat-impact`, `stop-impact`, `latch-impact`, `seated`,
    /// `at-stop`, `leave-stop`, `latched`, `stick`, `slip`.
    pub kind: &'static str,
    /// Lift.
    pub lift: f64,
    /// Velocity (before the impact for an impact).
    pub velocity: f64,
}

/// Every force on a body at one state.
#[derive(Debug, Clone, Copy, Default, Serialize, PartialEq)]
pub struct Forces {
    /// Load (case load + flow).
    pub load: f64,
    /// Gravity.
    pub gravity: f64,
    /// Elastic springs (closing, positive).
    pub spring: f64,
    /// Dampers (closing when opening).
    pub damper: f64,
    /// Expression elements (closing, positive).
    pub expression: f64,
    /// Friction force on the body (signed, as it acts).
    pub friction: f64,
    /// Acceleration.
    pub acceleration: f64,
}

/// Translation or rotation.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Translation,
    Rotation { axis: [f64; 3], arm: [f64; 3] },
}

/// A compiled body.
#[derive(Debug, Clone)]
pub struct Body {
    /// Name.
    pub name: String,
    /// The wall boundary that moves with it (RV2).
    pub boundary: Option<String>,
    /// Unit axis.
    pub axis: [f64; 3],
    /// Mass or moment of inertia that is accelerated: the body's own plus
    /// the moving share of its springs' mass.
    pub inertia: f64,
    /// The moving share of the springs' mass (kg), included in `inertia`.
    pub spring_mass: f64,
    /// Seat.
    pub seat: f64,
    /// Stop (the smaller of the given stop and the block of the springs).
    pub stop: f64,
    /// The stop as given.
    pub stop_given: f64,
    /// Restitution on the seat and on the stop.
    pub restitution: [f64; 2],
    /// Latch lift.
    pub latch_lift: Option<f64>,
    /// The spring law.
    pub law: SpringLaw,
    /// Largest sub-step.
    pub max_step: f64,
    /// The state.
    pub state: State,
    kind: Kind,
    gravity: [f64; 3],
    mass: f64,
    load: Option<Load>,
}

/// The case load of a body.
#[derive(Clone)]
struct Load(ForceFn);

impl std::fmt::Debug for Load {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "load")
    }
}

fn unit(key: &str, a: [f64; 3]) -> Result<[f64; 3], Error> {
    let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    if !(n.is_finite() && n > 0.0) {
        return Err(bad(key, "`axis` must not be zero"));
    }
    Ok([a[0] / n, a[1] / n, a[2] / n])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Rodrigues: `r` turned by `t` about the unit `k`.
fn rotate(r: [f64; 3], k: [f64; 3], t: f64) -> [f64; 3] {
    let (s, c) = t.sin_cos();
    let kxr = cross(k, r);
    let kr = dot(k, r);
    [
        r[0] * c + kxr[0] * s + k[0] * kr * (1.0 - c),
        r[1] * c + kxr[1] * s + k[1] * kr * (1.0 - c),
        r[2] * c + kxr[2] * s + k[2] * kr * (1.0 - c),
    ]
}

/// The number of state words integrated: x, v and six works.
const NY: usize = 8;

impl Body {
    /// Builds a body from its section; `compile` compiles the expressions.
    pub fn build(sec: &BodySection, compile: &Compiler<'_>) -> Result<Self, Error> {
        let key = format!("bodies.{}", sec.name);
        if sec.name.is_empty() {
            return Err(bad("bodies", "a body needs a `name`"));
        }
        let axis = unit(&key, sec.axis.unwrap_or([0.0, 1.0, 0.0]))?;
        let gravity = sec.gravity.unwrap_or([0.0; 3]);
        let (kind, inertia, mass) = match sec.motion.as_deref().unwrap_or("translation") {
            "translation" => {
                for (k, v) in [
                    ("inertia", sec.inertia.is_some()),
                    ("hinge", sec.hinge.is_some()),
                    ("center_of_mass", sec.center_of_mass.is_some()),
                ] {
                    if v {
                        return Err(bad(&key, format!("`{k}` is a key of a rotating body")));
                    }
                }
                let m = sec.mass.ok_or_else(|| bad(&key, "needs `mass` (kg)"))?;
                (Kind::Translation, m, m)
            }
            "rotation" => {
                let j = sec
                    .inertia
                    .ok_or_else(|| bad(&key, "a rotating body needs `inertia` (kg·m²)"))?;
                let m = sec.mass.unwrap_or(0.0);
                let arm = match (sec.hinge, sec.center_of_mass) {
                    (Some(h), Some(c)) => [c[0] - h[0], c[1] - h[1], c[2] - h[2]],
                    (_, None) => [0.0; 3],
                    (None, Some(_)) => {
                        return Err(bad(&key, "`center_of_mass` needs `hinge`"));
                    }
                };
                if gravity != [0.0; 3] && m > 0.0 && sec.center_of_mass.is_none() {
                    return Err(bad(
                        &key,
                        "gravity on a rotating body with a mass needs `hinge` and `center_of_mass`",
                    ));
                }
                (Kind::Rotation { axis, arm }, j, m)
            }
            o => {
                return Err(bad(&key, format!("motion `{o}`: translation or rotation")));
            }
        };
        if !(inertia.is_finite() && inertia > 0.0) || !(mass.is_finite() && mass >= 0.0) {
            return Err(bad(&key, "mass and inertia must be positive"));
        }
        let [seat, stop_given] = sec.lift;
        if !(seat.is_finite() && stop_given.is_finite() && stop_given > seat) {
            return Err(bad(
                &key,
                format!("`lift` = [{seat}, {stop_given}]: the stop must lie above the seat"),
            ));
        }
        let e_seat = sec.restitution.unwrap_or(0.0);
        let e_stop = sec.stop_restitution.unwrap_or(e_seat);
        for e in [e_seat, e_stop] {
            if !(0.0..=1.0).contains(&e) {
                return Err(bad(&key, format!("restitution {e} must lie in [0, 1]")));
            }
        }
        if let Some(l) = sec.latch_lift
            && !(l > seat && l <= stop_given)
        {
            return Err(bad(
                &key,
                "`latch_lift` must lie above the seat, at most the stop",
            ));
        }
        let law = SpringLaw::build(&key, &sec.springs, sec.spring_law.as_ref(), compile)?;
        // the springs' own mass: a share moves with the body (a real
        // mass-spring-damper), half their weight rests on it
        let (spring_mass, spring_weight) = law.masses();
        let (inertia, mass) = match kind {
            _ if spring_weight == 0.0 => (inertia, mass),
            Kind::Translation => (inertia + spring_mass, mass + 0.5 * spring_weight),
            Kind::Rotation { .. } => {
                return Err(bad(
                    &key,
                    "a spring `mass` on a hinged body is not supported (its share depends on \
                     the lever arm): add it to `inertia`",
                ));
            }
        };
        // The spring law's lift is measured from the seat.
        let stop = match law.block() {
            Some(b) => stop_given.min(seat + b),
            None => stop_given,
        };
        if stop <= seat {
            return Err(bad(&key, "the springs are solid at the seat"));
        }
        let load = match &sec.load {
            None => None,
            Some(l) => Some(Load(load_fn(&key, l, kind, compile)?)),
        };
        let lift0 = sec.start.lift.unwrap_or(seat);
        if !(lift0 >= seat && lift0 <= stop) {
            return Err(bad(
                &key,
                format!("start lift {lift0} lies outside [{seat}, {stop}]"),
            ));
        }
        let mut b = Self {
            name: sec.name.clone(),
            boundary: sec.boundary.clone(),
            axis,
            inertia,
            spring_mass,
            seat,
            stop,
            stop_given,
            restitution: [e_seat, e_stop],
            latch_lift: sec.latch_lift,
            law,
            max_step: 0.0,
            state: State::default(),
            kind,
            gravity,
            mass,
            load,
        };
        b.max_step = match sec.max_step {
            Some(h) if h.is_finite() && h > 0.0 => h,
            Some(h) => return Err(bad(&key, format!("max_step {h} must be positive"))),
            None => b.default_step(),
        };
        b.state = State {
            time: 0.0,
            lift: lift0,
            velocity: sec.start.velocity,
            mode: if sec.start.velocity != 0.0 {
                Mode::Free
            } else if lift0 == seat {
                Mode::Seated
            } else if lift0 == stop {
                Mode::AtStop
            } else {
                Mode::Free
            },
            latched: false,
            impacts: 0,
            ledger: Ledger {
                kinetic_start: 0.5 * inertia * sec.start.velocity * sec.start.velocity,
                ..Default::default()
            },
        };
        Ok(b)
    }

    /// A sub-step that resolves the stiffest part of the spring law (100
    /// steps per period) and the damping.
    fn default_step(&self) -> f64 {
        let n = 64;
        let span = self.stop - self.seat;
        let mut kmax: f64 = 0.0;
        for i in 0..n {
            let a = i as f64 / n as f64 * span;
            let b = (i + 1) as f64 / n as f64 * span;
            kmax = kmax.max((self.law.spring(b) - self.law.spring(a)) / (b - a));
        }
        let mut h: f64 = 1e-3;
        if kmax > 0.0 {
            h = h.min(2.0 * std::f64::consts::PI * (self.inertia / kmax).sqrt() / 100.0);
        }
        let c = damping(&self.law.root);
        if c > 0.0 {
            h = h.min(0.5 * self.inertia / c);
        }
        h
    }

    /// Kinetic energy.
    pub fn kinetic(&self) -> f64 {
        0.5 * self.inertia * self.state.velocity * self.state.velocity
    }

    /// The generalised gravity force at lift `x`.
    fn gravity_at(&self, x: f64) -> f64 {
        match self.kind {
            Kind::Translation => self.mass * dot(self.gravity, self.axis),
            Kind::Rotation { axis, arm } => {
                if self.mass == 0.0 {
                    return 0.0;
                }
                let r = rotate(arm, axis, x - self.seat);
                let f = [
                    self.mass * self.gravity[0],
                    self.mass * self.gravity[1],
                    self.mass * self.gravity[2],
                ];
                dot(cross(r, f), axis)
            }
        }
    }

    /// The case load at a state.
    fn case_load(&self, t: f64, x: f64, v: f64) -> f64 {
        self.load.as_ref().map_or(0.0, |f| (f.0)(x, v, t))
    }

    /// Every force at a state, with `ext` the flow's force and `sign` the
    /// direction of friction (+1 opposes opening motion, 0 none).
    fn forces_at(&self, t: f64, x: f64, v: f64, ext: &Ext<'_>, sign: f64) -> Forces {
        let law = self.law.forces(x - self.seat, v, t);
        let load = self.case_load(t, x, v) + ext(t, x, v);
        let gravity = self.gravity_at(x);
        let friction = -sign * law.friction;
        let acc =
            (load + gravity - law.spring - law.damper - law.expression + friction) / self.inertia;
        Forces {
            load,
            gravity,
            spring: law.spring,
            damper: law.damper,
            expression: law.expression,
            friction,
            acceleration: acc,
        }
    }

    /// The forces at the current state (for output).
    pub fn forces(&self, ext: &Ext<'_>) -> Forces {
        let s = &self.state;
        if s.mode != Mode::Free {
            let mut f = self.forces_at(s.time, s.lift, 0.0, ext, 0.0);
            // the seat, the stop or the static friction carries the rest
            let rest = f.load + f.gravity - f.spring - f.expression;
            if s.mode == Mode::Stuck {
                f.friction = -rest;
            }
            f.acceleration = 0.0;
            return f;
        }
        let sign = self.friction_sign(s.time, s.lift, s.velocity, ext);
        self.forces_at(s.time, s.lift, s.velocity, ext, sign)
    }

    /// The net force at rest (no friction, no damper).
    fn rest_force(&self, t: f64, x: f64, ext: &Ext<'_>) -> f64 {
        let f = self.forces_at(t, x, 0.0, ext, 0.0);
        f.load + f.gravity - f.spring - f.expression
    }

    fn friction_total(&self) -> f64 {
        self.law.forces(0.0, 0.0, 0.0).friction
    }

    fn friction_sign(&self, t: f64, x: f64, v: f64, ext: &Ext<'_>) -> f64 {
        if self.friction_total() == 0.0 {
            return 0.0;
        }
        if v != 0.0 {
            return v.signum();
        }
        self.rest_force(t, x, ext).signum()
    }

    fn lower(&self) -> f64 {
        match (self.state.latched, self.latch_lift) {
            (true, Some(l)) => l,
            _ => self.seat,
        }
    }

    fn rhs(&self, t: f64, y: &[f64; NY], ext: &Ext<'_>, sign: f64) -> [f64; NY] {
        let (x, v) = (y[0], y[1]);
        let f = self.forces_at(t, x, v, ext, sign);
        [
            v,
            f.acceleration,
            f.load * v,
            f.gravity * v,
            -f.spring * v,
            -f.damper * v,
            -f.expression * v,
            f.friction * v,
        ]
    }

    fn rk4(&self, t: f64, y: &[f64; NY], h: f64, ext: &Ext<'_>, sign: f64) -> [f64; NY] {
        let add = |a: &[f64; NY], b: &[f64; NY], s: f64| -> [f64; NY] {
            std::array::from_fn(|i| a[i] + s * b[i])
        };
        let k1 = self.rhs(t, y, ext, sign);
        let k2 = self.rhs(t + 0.5 * h, &add(y, &k1, 0.5 * h), ext, sign);
        let k3 = self.rhs(t + 0.5 * h, &add(y, &k2, 0.5 * h), ext, sign);
        let k4 = self.rhs(t + h, &add(y, &k3, h), ext, sign);
        std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
    }

    fn pack(&self) -> [f64; NY] {
        let s = &self.state;
        let l = &s.ledger;
        [
            s.lift,
            s.velocity,
            l.load,
            l.gravity,
            l.spring,
            l.damper,
            l.expression,
            l.friction,
        ]
    }

    fn unpack(&mut self, y: &[f64; NY]) {
        let s = &mut self.state;
        s.lift = y[0];
        s.velocity = y[1];
        s.ledger.load = y[2];
        s.ledger.gravity = y[3];
        s.ledger.spring = y[4];
        s.ledger.damper = y[5];
        s.ledger.expression = y[6];
        s.ledger.friction = y[7];
    }

    /// Advances the body by `dt` under the flow's force `ext(t, x, v)` (zero
    /// without a flow) and appends its events.
    pub fn advance(&mut self, dt: f64, ext: &Ext<'_>, events: &mut Vec<Event>) {
        if dt.is_nan() || dt <= 0.0 {
            return;
        }
        let n = (dt / self.max_step).ceil().max(1.0) as usize;
        let h = dt / n as f64;
        let t0 = self.state.time;
        for i in 0..n {
            let end = if i + 1 == n {
                t0 + dt
            } else {
                t0 + (i + 1) as f64 * h
            };
            self.substep(end, h, ext, events);
            self.state.time = end;
        }
    }

    /// One sub-step to the time `end`, events included.
    fn substep(&mut self, end: f64, h: f64, ext: &Ext<'_>, events: &mut Vec<Event>) {
        let mut guard = 0;
        while self.state.time < end {
            guard += 1;
            let t = self.state.time;
            let left = end - t;
            if guard > 1000 {
                // a chatter of impacts: the body rests where it is
                self.rest_on_bound(ext, events);
                self.state.time = end;
                return;
            }
            match self.state.mode {
                Mode::Free => self.free(t, left, h, ext, events),
                _ => self.at_rest(t, left, ext, events),
            }
        }
    }

    /// Ends a chatter: the body rests on the bound it is nearest to.
    fn rest_on_bound(&mut self, ext: &Ext<'_>, events: &mut Vec<Event>) {
        let s = &mut self.state;
        let lo = match (s.latched, self.latch_lift) {
            (true, Some(l)) => l,
            _ => self.seat,
        };
        let ke = 0.5 * self.inertia * s.velocity * s.velocity;
        s.ledger.impact += ke;
        s.velocity = 0.0;
        if (s.lift - lo).abs() <= (self.stop - s.lift).abs() {
            s.lift = lo;
            s.mode = Mode::Seated;
            events.push(Event {
                time: s.time,
                kind: "seated",
                lift: s.lift,
                velocity: 0.0,
            });
        } else {
            s.lift = self.stop;
            s.mode = Mode::AtStop;
            events.push(Event {
                time: s.time,
                kind: "at-stop",
                lift: s.lift,
                velocity: 0.0,
            });
        }
        let _ = ext;
    }

    /// Free motion for at most `left`; stops at the first event.
    fn free(&mut self, t: f64, left: f64, h: f64, ext: &Ext<'_>, events: &mut Vec<Event>) {
        let fr = self.friction_total();
        // starting at rest with friction: stick or slip
        if fr > 0.0 && self.state.velocity == 0.0 {
            let n = self.rest_force(t, self.state.lift, ext);
            if n.abs() <= fr {
                self.state.mode = Mode::Stuck;
                events.push(Event {
                    time: t,
                    kind: "stick",
                    lift: self.state.lift,
                    velocity: 0.0,
                });
                return;
            }
        }
        let sign = self.friction_sign(t, self.state.lift, self.state.velocity, ext);
        let y0 = self.pack();
        let lo = self.lower();
        let hi = self.stop;
        let latch = match (self.state.latched, self.latch_lift) {
            (false, Some(l)) => Some(l),
            _ => None,
        };
        // the event functions; an event when one is negative at the end
        let g = |y: &[f64; NY]| -> [f64; 3] {
            [
                y[0] - lo,
                hi - y[0],
                if sign != 0.0 { y[1] * sign } else { 1.0 },
            ]
        };
        let step = left.min(h);
        let y1 = self.rk4(t, &y0, step, ext, sign);
        let g1 = g(&y1);
        if g1.iter().all(|v| *v >= 0.0) {
            self.unpack(&y1);
            self.state.time = t + step;
            if let Some(l) = latch
                && self.state.lift >= l
            {
                self.state.latched = true;
                events.push(Event {
                    time: self.state.time,
                    kind: "latched",
                    lift: self.state.lift,
                    velocity: self.state.velocity,
                });
            }
            return;
        }
        // locate the first event: the smallest fraction at which an event
        // function turns negative
        let mut first = (step, usize::MAX);
        for (i, gv) in g1.iter().enumerate() {
            if *gv >= 0.0 {
                continue;
            }
            let (mut a, mut b) = (0.0, step);
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                if m <= a || m >= b {
                    break;
                }
                if g(&self.rk4(t, &y0, m, ext, sign))[i] < 0.0 {
                    b = m;
                } else {
                    a = m;
                }
            }
            if b < first.0 || first.1 == usize::MAX {
                first = (b, i);
            }
        }
        let (te, which) = first;
        let mut y = self.rk4(t, &y0, te, ext, sign);
        let time = t + te;
        match which {
            0 | 1 => {
                let (bound, e, kind) = if which == 0 {
                    let latch_hit = self.state.latched && self.latch_lift.is_some();
                    (
                        lo,
                        if latch_hit { 0.0 } else { self.restitution[0] },
                        if latch_hit {
                            "latch-impact"
                        } else {
                            "seat-impact"
                        },
                    )
                } else {
                    (hi, self.restitution[1], "stop-impact")
                };
                let v = y[1];
                y[0] = bound;
                let vn = -e * v;
                y[1] = vn;
                self.unpack(&y);
                self.state.time = time;
                self.state.impacts += 1;
                self.state.ledger.impact += 0.5 * self.inertia * (v * v - vn * vn);
                events.push(Event {
                    time,
                    kind,
                    lift: bound,
                    velocity: v,
                });
                // rest when the rebound is negligible and the forces push
                // into the bound
                let n = self.rest_force(time, bound, ext);
                let into = if which == 0 { n <= 0.0 } else { n >= 0.0 };
                let tiny = vn.abs() * h <= 1e-9 * (self.stop - self.seat);
                if into && tiny {
                    let s = &mut self.state;
                    s.ledger.impact += 0.5 * self.inertia * vn * vn;
                    s.velocity = 0.0;
                    s.mode = if which == 0 {
                        Mode::Seated
                    } else {
                        Mode::AtStop
                    };
                    events.push(Event {
                        time,
                        kind: if which == 0 { "seated" } else { "at-stop" },
                        lift: bound,
                        velocity: 0.0,
                    });
                }
            }
            _ => {
                // the velocity passed zero under friction
                y[1] = 0.0;
                self.unpack(&y);
                self.state.time = time;
                let n = self.rest_force(time, y[0], ext);
                if n.abs() <= self.friction_total() {
                    self.state.mode = Mode::Stuck;
                    events.push(Event {
                        time,
                        kind: "stick",
                        lift: y[0],
                        velocity: 0.0,
                    });
                }
            }
        }
    }

    /// At rest for at most `left`: leaves at the time the forces turn.
    fn at_rest(&mut self, t: f64, left: f64, ext: &Ext<'_>, events: &mut Vec<Event>) {
        let x = self.state.lift;
        let mode = self.state.mode;
        let fr = self.friction_total();
        let leaves = |n: f64| -> bool {
            match mode {
                // the guide friction holds a resting body too
                Mode::Seated => n > fr,
                Mode::AtStop => n < -fr,
                Mode::Stuck => n.abs() > fr,
                Mode::Free => true,
            }
        };
        let end = t + left;
        if !leaves(self.rest_force(end, x, ext)) {
            self.state.time = end;
            return;
        }
        let (mut a, mut b) = (t, end);
        if !leaves(self.rest_force(t, x, ext)) {
            for _ in 0..200 {
                let m = 0.5 * (a + b);
                if m <= a || m >= b {
                    break;
                }
                if leaves(self.rest_force(m, x, ext)) {
                    b = m;
                } else {
                    a = m;
                }
            }
        } else {
            b = t;
        }
        self.state.time = b;
        self.state.mode = Mode::Free;
        events.push(Event {
            time: b,
            kind: match mode {
                Mode::Seated => "lift-off",
                Mode::AtStop => "leave-stop",
                _ => "slip",
            },
            lift: x,
            velocity: 0.0,
        });
        if b >= end {
            // leaves exactly at the end of the sub-step: the next one moves
            self.state.time = end;
        }
    }
}

/// The flow's force on a body as a function of time, lift and velocity.
pub type Ext<'a> = dyn Fn(f64, f64, f64) -> f64 + 'a;

/// No flow force.
pub fn no_flow(_: f64, _: f64, _: f64) -> f64 {
    0.0
}

fn damping(n: &spring::Node) -> f64 {
    match n {
        spring::Node::Damper { c, .. } => *c,
        spring::Node::Parallel(v) | spring::Node::Series(v) => v.iter().map(damping).sum(),
        _ => 0.0,
    }
}

fn load_fn(key: &str, l: &LoadKeys, kind: Kind, compile: &Compiler<'_>) -> Result<ForceFn, Error> {
    let expr = |name: &str, v: &Option<spring::ForceKey>| -> Result<Option<ForceFn>, Error> {
        match v {
            None => Ok(None),
            Some(spring::ForceKey::Number(x)) => {
                let x = *x;
                Ok(Some(std::sync::Arc::new(move |_, _, _| x)))
            }
            Some(spring::ForceKey::Text(s)) => Ok(Some(compile(&format!("{key}.load.{name}"), s)?)),
            Some(spring::ForceKey::List(_)) => Err(bad(
                &format!("{key}.load.{name}"),
                "a number or an expression of x, v, t",
            )),
        }
    };
    let force = expr("force", &l.force)?;
    let pressure = expr("pressure", &l.pressure)?;
    let scale = match (&pressure, l.area, l.arm, kind) {
        (None, None, None, _) => 0.0,
        (Some(_), Some(a), None, Kind::Translation) if a > 0.0 => a,
        (Some(_), Some(a), Some(r), Kind::Rotation { .. }) if a > 0.0 => a * r,
        (Some(_), _, _, Kind::Translation) => {
            return Err(bad(&format!("{key}.load"), "`pressure` needs `area` > 0"));
        }
        (Some(_), _, _, Kind::Rotation { .. }) => {
            return Err(bad(
                &format!("{key}.load"),
                "`pressure` on a rotating body needs `area` > 0 and `arm`",
            ));
        }
        (None, _, _, _) => {
            return Err(bad(
                &format!("{key}.load"),
                "`area` and `arm` go with `pressure`",
            ));
        }
    };
    Ok(std::sync::Arc::new(move |x, v, t| {
        force.as_ref().map_or(0.0, |f| f(x, v, t))
            + pressure.as_ref().map_or(0.0, |p| scale * p(x, v, t))
    }))
}

/// A compiler that refuses every expression (for cases without them).
pub fn no_expressions(key: &str, _: &str) -> Result<ForceFn, Error> {
    Err(bad(
        key,
        "expressions need the solver's expression compiler",
    ))
}

pub mod run;
