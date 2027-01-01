//! Nozzles that pour (step 42, PO2): liquid that comes into the domain
//! through openings, `[[nozzle]]`.
//!
//! An opening is a pattern of sites, each as large as a particle. Behind it
//! stands a plug of layers of particles, as deep as the kernel, that goes
//! with the velocity of the nozzle and of the flow through it; a layer that
//! passes the opening is free from there on, and a new one joins the end of
//! the plug (the layers of particles at an inlet of Lastiwka, Basa & Quinlan
//! 2009, Int. J. Numer. Methods Fluids 61, and of Federico et al. 2012, Eur.
//! J. Mech. B 34). The plug goes as far as the integral of the flow: the
//! mass poured is that of the case to a layer, and the sites carry the mass
//! flow whatever area the pattern has.

use crate::{Error, codes};
use foehncraft_kernels::sph_step::{Leads, NOZZLES};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// The shape of an opening.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Opening {
    /// A round hole of a `diameter`; in 2D a gap as wide as that.
    #[default]
    Round,
    /// A rectangle of a `length` along `along` and a `width`; in 2D a gap of
    /// that `width`.
    Slot,
}

/// How the flow goes over time.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum Flow {
    /// The same all the time (kg/s).
    Constant(f64),
    /// Points (s, kg/s) with straight lines between them; the first and the
    /// last value hold before and after. Two points at the same time are a
    /// step.
    Table(Vec<[f64; 2]>),
}

/// How the nozzle moves.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(untagged)]
pub enum Track {
    /// A file with a line `t, x, y, z` (s, m) for every point, relative to
    /// the case file; a first line of names is skipped.
    File(PathBuf),
    /// The points `[t, x, y, z]` themselves.
    Points(Vec<[f64; 4]>),
}

/// Several equal nozzles in one pattern about `position`.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "lowercase", deny_unknown_fields)]
pub enum Array {
    /// A row along `along`.
    Row {
        /// Number of nozzles.
        count: usize,
        /// Distance between their centres (m).
        pitch: f64,
    },
    /// A ring around the axis of the nozzle; the first one lies along
    /// `along`.
    Ring {
        /// Number of nozzles.
        count: usize,
        /// Radius of the circle through their centres (m).
        radius: f64,
    },
    /// Rows and columns, the first count and pitch along `along`.
    Grid {
        /// Numbers of nozzles.
        count: [usize; 2],
        /// Distances between their centres (m).
        pitch: [f64; 2],
    },
}

/// `[[nozzle]]`: an opening through which liquid comes in, or several equal
/// ones.
#[derive(Debug, Clone, PartialEq, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Nozzle {
    /// Name.
    pub name: String,
    /// The shape of the opening.
    #[serde(default)]
    pub shape: Opening,
    /// Diameter of a round opening (m).
    #[serde(default)]
    pub diameter: Option<f64>,
    /// Length of a slot along `along` (m; not in 2D).
    #[serde(default)]
    pub length: Option<f64>,
    /// Width of a slot (m).
    #[serde(default)]
    pub width: Option<f64>,
    /// Centre of the opening, or of the pattern of an `array` (m); not with
    /// a `path`.
    #[serde(default)]
    pub position: Option<[f64; 3]>,
    /// The way the liquid leaves, of any length (default: that of gravity).
    #[serde(default)]
    pub direction: Option<[f64; 3]>,
    /// The direction of the length of a slot and of a row (default: x, or y
    /// for a nozzle that points along x); what lies along `direction` is
    /// taken out.
    #[serde(default)]
    pub along: Option<[f64; 3]>,
    /// Temperature (K) of the liquid that comes out (default: that of its
    /// fluid), with `[energy]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The name of a fluid of `[fluids]` (default: that of `[fluid]`).
    #[serde(default)]
    pub fluid: Option<String>,
    /// Mass flow of every nozzle (kg/s; in 2D per metre of depth).
    pub flow: Flow,
    /// The way of a nozzle that moves, in place of `position`.
    #[serde(default)]
    pub path: Option<Track>,
    /// Several equal nozzles.
    #[serde(default)]
    pub array: Option<Array>,
}

fn bad<T>(name: &str, what: impl std::fmt::Display) -> Result<T, Error> {
    Err(Error::new(codes::CASE, format!("nozzle `{name}`: {what}")))
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let l = dot(a, a).sqrt();
    (l.is_finite() && l > 0.0).then(|| a.map(|v| v / l))
}

/// A mass flow over time with its integral.
#[derive(Debug, Clone, PartialEq)]
pub struct Rate {
    /// Times and values, in order.
    points: Vec<[f64; 2]>,
    /// The integral from 0 to every point.
    sums: Vec<f64>,
}

impl Rate {
    /// Checks the points.
    pub fn new(name: &str, f: &Flow) -> Result<Self, Error> {
        let points = match f {
            Flow::Constant(q) => vec![[0.0, *q]],
            Flow::Table(p) => p.clone(),
        };
        if points.is_empty() {
            return bad(name, "`flow` has no points");
        }
        if !points
            .iter()
            .all(|p| p[0].is_finite() && p[1].is_finite() && p[1] >= 0.0)
        {
            return bad(name, "`flow` must be finite and not negative");
        }
        if points.windows(2).any(|w| w[1][0] < w[0][0]) {
            return bad(name, "the times of `flow` must not go back");
        }
        let mut out = Self {
            sums: vec![0.0; points.len()],
            points,
        };
        for k in 1..out.points.len() {
            let ([a, p], [b, q]) = (out.points[k - 1], out.points[k]);
            out.sums[k] = out.sums[k - 1] + 0.5 * (b - a) * (p + q);
        }
        // from t = 0 on
        let first = out.sum(0.0);
        out.sums.iter_mut().for_each(|s| *s -= first);
        Ok(out)
    }

    /// The flow at a time.
    pub fn at(&self, t: f64) -> f64 {
        let k = self.points.partition_point(|p| p[0] <= t);
        match (k.checked_sub(1), self.points.get(k)) {
            (None, _) => self.points[0][1],
            (Some(j), None) => self.points[j][1],
            (Some(j), Some([b, q])) => {
                let [a, p] = self.points[j];
                p + (q - p) * (t - a) / (b - a)
            }
        }
    }

    /// Its integral from 0 to a time.
    pub fn sum(&self, t: f64) -> f64 {
        let k = self.points.partition_point(|p| p[0] <= t);
        let j = k.saturating_sub(1);
        self.sums[j] + 0.5 * (t - self.points[j][0]) * (self.points[j][1] + self.at(t))
    }

    /// The points, in order.
    pub fn points(&self) -> &[[f64; 2]] {
        &self.points
    }

    /// The largest value.
    pub fn largest(&self) -> f64 {
        self.points.iter().map(|p| p[1]).fold(0.0, f64::max)
    }
}

/// The way of a nozzle.
#[derive(Debug, Clone, PartialEq)]
pub struct Way {
    points: Vec<[f64; 4]>,
}

impl Way {
    /// The way of a nozzle; a path file is read relative to `base`.
    pub fn new(n: &Nozzle, base: &Path) -> Result<Self, Error> {
        let points = match (&n.path, n.position) {
            (None, Some([x, y, z])) => vec![[0.0, x, y, z]],
            (Some(Track::Points(p)), None) => p.clone(),
            (Some(Track::File(f)), None) => read_track(&n.name, &base.join(f))?,
            _ => return bad(&n.name, "give either `position` or `path`"),
        };
        if points.is_empty() || points.iter().flatten().any(|v| !v.is_finite()) {
            return bad(
                &n.name,
                "the path needs at least one point, all of them finite",
            );
        }
        if points.windows(2).any(|w| w[1][0] <= w[0][0]) {
            return bad(&n.name, "the times of the path must rise");
        }
        Ok(Self { points })
    }

    /// Where the centre is at a time.
    pub fn at(&self, t: f64) -> [f64; 3] {
        let of = |p: &[f64; 4]| [p[1], p[2], p[3]];
        let k = self.points.partition_point(|p| p[0] <= t);
        match (k.checked_sub(1), self.points.get(k)) {
            (None, _) => of(&self.points[0]),
            (Some(j), None) => of(&self.points[j]),
            (Some(j), Some(b)) => {
                let a = &self.points[j];
                let s = (t - a[0]) / (b[0] - a[0]);
                [1, 2, 3].map(|d| a[d] + s * (b[d] - a[d]))
            }
        }
    }

    /// The points `[t, x, y, z]`, in order.
    pub fn points(&self) -> &[[f64; 4]] {
        &self.points
    }

    /// The largest speed.
    pub fn speed(&self) -> f64 {
        let of = |w: &[[f64; 4]]| {
            let d = [1, 2, 3].map(|d| w[1][d] - w[0][d]);
            dot(d, d).sqrt() / (w[1][0] - w[0][0])
        };
        self.points.windows(2).map(of).fold(0.0, f64::max)
    }
}

/// The points of a path file.
fn read_track(name: &str, file: &Path) -> Result<Vec<[f64; 4]>, Error> {
    let text = match std::fs::read_to_string(file) {
        Ok(t) => t,
        Err(e) => return bad(name, format!("{}: {e}", file.display())),
    };
    let mut out = Vec::new();
    for (k, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let v: Result<Vec<f64>, _> = line.split(',').map(|s| s.trim().parse()).collect();
        match v.as_deref() {
            Ok(&[t, x, y, z]) => out.push([t, x, y, z]),
            Err(_) if out.is_empty() && k == 0 => {}
            _ => {
                return bad(
                    name,
                    format!("{}, line {}: not `t, x, y, z`", file.display(), k + 1),
                );
            }
        }
    }
    Ok(out)
}

/// The sites of one opening, each as large as a particle, in the plane of
/// the unit vectors `e` and `f`.
fn sites(
    n: &Nozzle,
    dx: f64,
    planar: bool,
    e: [f64; 3],
    f: [f64; 3],
) -> Result<Vec<[f64; 3]>, Error> {
    let need = |what: &str, v: Option<f64>| match v {
        Some(v) if v.is_finite() && v > 0.0 => Ok(v),
        _ => bad(&n.name, format!("the opening needs a positive `{what}`")),
    };
    let put = |a: f64, b: f64| [0, 1, 2].map(|d| a * e[d] + b * f[d]);
    let across = |l: f64| (l / dx).round().max(1.0) as usize;
    let line = |k: usize, i: usize, l: f64| (i as f64 + 0.5) / k as f64 * l - 0.5 * l;
    let (unused, out) = match n.shape {
        Opening::Round => {
            let d = need("diameter", n.diameter)?;
            let out = if planar {
                let k = across(d);
                (0..k).map(|i| put(line(k, i, d), 0.0)).collect()
            } else {
                // rings a spacing wide, each with the particles of its area
                let r = 0.5 * d;
                let rings = across(r);
                let all = (std::f64::consts::PI * (r / dx).powi(2)).round().max(1.0);
                let until = |k: usize| (all * (k as f64 / rings as f64).powi(2)).round() as usize;
                let mut out = Vec::new();
                for k in 0..rings {
                    let m = until(k + 1) - until(k);
                    let at = if m == 1 && k == 0 {
                        0.0
                    } else {
                        r * (k as f64 + 0.5) / rings as f64
                    };
                    for i in 0..m {
                        // (every ring turned by the golden angle: no rays)
                        let a = std::f64::consts::TAU * i as f64 / m as f64 + 2.399_963 * k as f64;
                        out.push(put(
                            at * foehncraft_core::math::cos(a),
                            at * foehncraft_core::math::sin(a),
                        ));
                    }
                }
                out
            };
            (n.length.is_some() || n.width.is_some(), out)
        }
        Opening::Slot => {
            let w = need("width", n.width)?;
            let out = if planar {
                let k = across(w);
                (0..k).map(|i| put(line(k, i, w), 0.0)).collect()
            } else {
                let l = need("length", n.length)?;
                let (k, m) = (across(l), across(w));
                (0..k * m)
                    .map(|i| put(line(k, i / m, l), line(m, i % m, w)))
                    .collect()
            };
            (n.diameter.is_some(), out)
        }
    };
    if unused {
        return bad(
            &n.name,
            "a round opening has a `diameter`, a slot a `length` and a `width`",
        );
    }
    Ok(out)
}

/// Where the openings of a `[[nozzle]]` lie and which way they look.
#[derive(Debug, Clone, PartialEq)]
pub struct Mouths {
    /// The way the liquid leaves (unit length).
    pub direction: [f64; 3],
    /// The direction of a row and of the length of a slot (unit length; in
    /// 2D across the opening).
    pub along: [f64; 3],
    /// The direction across both (unit length).
    pub across: [f64; 3],
    /// The centre of every opening, from that of the pattern.
    pub centres: Vec<[f64; 3]>,
}

impl Mouths {
    /// The openings of a nozzle in a case of 2 or 3 dimensions.
    pub fn new(n: &Nozzle, dimension: usize, gravity: [f64; 3]) -> Result<Self, Error> {
        let planar = dimension == 2;
        let Some(direction) = unit(n.direction.unwrap_or(gravity)) else {
            return bad(
                &n.name,
                "`direction` must have a length (default: that of gravity)",
            );
        };
        if planar && direction[2] != 0.0 {
            return bad(&n.name, "`direction` lies in the plane of a 2D case");
        }
        let first = n.along.unwrap_or(if direction[0].abs() > 0.9 {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        });
        let first = if planar {
            [-direction[1], direction[0], 0.0]
        } else {
            first
        };
        let s = dot(first, direction);
        let Some(e) = unit([0, 1, 2].map(|d| first[d] - s * direction[d]))
            .filter(|_| s.abs() < 0.999_999 * dot(first, first).sqrt())
        else {
            return bad(&n.name, "`along` must not point along `direction`");
        };
        let f = crate::solve::cross(direction, e);
        let pos = |v: f64| v.is_finite() && v > 0.0;
        let middle = |i: usize, k: usize| i as f64 - 0.5 * (k as f64 - 1.0);
        let put = |a: f64, b: f64| [0, 1, 2].map(|d| a * e[d] + b * f[d]);
        let centres: Vec<[f64; 3]> = match n.array {
            None => vec![[0.0; 3]],
            Some(Array::Row { count, pitch }) if count > 0 && pos(pitch) => (0..count)
                .map(|i| put(middle(i, count) * pitch, 0.0))
                .collect(),
            Some(Array::Ring { count, radius }) if count > 0 && pos(radius) && !planar => (0
                ..count)
                .map(|i| {
                    let a = std::f64::consts::TAU * i as f64 / count as f64;
                    put(
                        radius * foehncraft_core::math::cos(a),
                        radius * foehncraft_core::math::sin(a),
                    )
                })
                .collect(),
            Some(Array::Grid {
                count: [k, m],
                pitch: [p, q],
            }) if k > 0 && m > 0 && pos(p) && pos(q) && !planar => (0..k * m)
                .map(|i| put(middle(i / m, k) * p, middle(i % m, m) * q))
                .collect(),
            _ => {
                return bad(
                    &n.name,
                    "`array` needs counts and distances above 0; a ring and a grid need a 3D case",
                );
            }
        };
        Ok(Self {
            direction,
            along: e,
            across: f,
            centres,
        })
    }
}

/// A `[[nozzle]]` ready to pour.
#[derive(Debug, Clone)]
pub(crate) struct Plug {
    name: String,
    rate: Rate,
    way: Way,
    direction: [f64; 3],
    /// The sites of all openings, from the centre.
    sites: Vec<[f64; 3]>,
    openings: usize,
    /// The number of the fluid, and its density.
    fluid: u8,
    density: f64,
    /// Its temperature.
    temperature: f64,
    /// Mass of a particle.
    pub(crate) mass: f64,
    dx: f64,
    /// Depth of the plug.
    depth: f64,
    /// Density times area of the sites of one opening.
    carries: f64,
    /// Layers made so far.
    pub(crate) layers: u64,
}

/// A particle that joins a plug.
pub(crate) struct Fresh {
    pub(crate) x: [f64; 3],
    /// Number of the nozzle from 1 on.
    pub(crate) nozzle: u8,
    pub(crate) fluid: u8,
    pub(crate) density: f64,
    pub(crate) temperature: f64,
    pub(crate) mass: f64,
}

/// What the plugs of a case are made with.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Grain {
    pub(crate) dimension: usize,
    pub(crate) spacing: f64,
    /// Reach of the kernel.
    pub(crate) support: f64,
    pub(crate) gravity: [f64; 3],
}

impl Plug {
    fn new(
        n: &Nozzle,
        g: Grain,
        (fluid, density, temperature): (u8, f64, f64),
        base: &Path,
    ) -> Result<Self, Error> {
        let (planar, dx) = (g.dimension == 2, g.spacing);
        let m = Mouths::new(n, g.dimension, g.gravity)?;
        let one = sites(n, dx, planar, m.along, m.across)?;
        let (direction, centres) = (m.direction, m.centres);
        let near = |a: &[f64; 3], b: &[f64; 3]| {
            let d = [0, 1, 2].map(|d| a[d] - b[d]);
            dot(d, d) < (0.5 * dx).powi(2)
        };
        let add = |c: &[f64; 3], s: &[f64; 3]| [0, 1, 2].map(|d| c[d] + s[d]);
        for (k, c) in centres.iter().enumerate() {
            let over = centres[..k]
                .iter()
                .any(|o| (one.iter()).any(|s| one.iter().any(|t| near(&add(c, s), &add(o, t)))));
            if over {
                return bad(&n.name, "the openings of the `array` overlap");
            }
        }
        let mass = density * dx.powi(g.dimension as i32);
        Ok(Self {
            name: n.name.clone(),
            rate: Rate::new(&n.name, &n.flow)?,
            way: Way::new(n, base)?,
            direction,
            carries: mass * one.len() as f64 / dx,
            openings: centres.len(),
            sites: (centres.iter())
                .flat_map(|c| one.iter().map(move |s| add(c, s)))
                .collect(),
            fluid,
            density,
            temperature: n.temperature.unwrap_or(temperature),
            mass,
            dx,
            // (the last half keeps a layer that joins late away from what
            // the particles at the opening feel)
            depth: g.support + 2.0 * dx,
            layers: 0,
        })
    }

    /// How far the plug has gone at a time.
    fn gone(&self, t: f64) -> f64 {
        self.rate.sum(t) / self.carries
    }

    /// Layers that were in the plug or past the opening when it had gone
    /// `gone`, and stand before `at` (from the opening, along its
    /// direction).
    fn beyond(&self, gone: f64, at: f64) -> u64 {
        (((gone - at) / self.dx + 0.5).floor()).max(0.0) as u64
    }

    /// The box of the plug and the opening over the whole way.
    fn bounds(&self, end: f64) -> ([f64; 3], [f64; 3]) {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let times = self.way.points.iter().map(|p| p[0].clamp(0.0, end));
        for t in times.chain([0.0, end]) {
            let c = self.way.at(t);
            for s in &self.sites {
                for back in [0.0, self.depth + self.dx] {
                    for d in 0..3 {
                        let x = c[d] + s[d] - back * self.direction[d];
                        lo[d] = lo[d].min(x);
                        hi[d] = hi[d].max(x);
                    }
                }
            }
        }
        (lo, hi)
    }
}

/// The nozzles of a run.
#[derive(Debug, Clone, Default)]
pub(crate) struct Nozzles {
    pub(crate) plugs: Vec<Plug>,
}

impl Nozzles {
    /// The nozzles of a case, no layer made yet.
    pub(crate) fn new(c: &crate::case::Case) -> Result<Self, Error> {
        let s = &c.sph;
        let g = Grain {
            dimension: s.dimension,
            spacing: s.spacing,
            support: 2.0 * s.smoothing() * s.spacing,
            gravity: s.gravity,
        };
        let materials = c.materials();
        let plug = |n: &Nozzle| {
            let fluid = match &n.fluid {
                None => 0,
                Some(f) => match c.fluids.keys().position(|k| k == f) {
                    Some(k) => k + 1,
                    None => {
                        return bad(&n.name, format!("`[fluids]` does not have its fluid `{f}`"));
                    }
                },
            };
            let m = &materials[fluid];
            Plug::new(n, g, (fluid as u8, m.density, m.temperature), &c.base)
        };
        if c.nozzle.len() > NOZZLES {
            return Err(Error::new(
                codes::CASE,
                format!("a case takes at most {NOZZLES} `[[nozzle]]` tables; an `array` is one"),
            ));
        }
        Ok(Self {
            plugs: c.nozzle.iter().map(plug).collect::<Result<_, _>>()?,
        })
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.plugs.is_empty()
    }

    /// The box that the plugs need.
    pub(crate) fn bounds(&self, end: f64) -> Option<([f64; 3], [f64; 3])> {
        let join = |a: ([f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3])| {
            (
                [0, 1, 2].map(|d| a.0[d].min(b.0[d])),
                [0, 1, 2].map(|d| a.1[d].max(b.1[d])),
            )
        };
        self.plugs.iter().map(|p| p.bounds(end)).reduce(join)
    }

    /// The largest speed with which liquid in free fall reaches a place
    /// where −g·x is `bottom`.
    pub(crate) fn speed(&self, g: [f64; 3], bottom: f64) -> f64 {
        let of = |p: &Plug| {
            let u = p.rate.largest() / p.carries + p.way.speed();
            let heads = p.way.points.iter().map(|q| -dot(g, [q[1], q[2], q[3]]));
            let top = heads.fold(f64::NEG_INFINITY, f64::max);
            (u * u + 2.0 * (top - bottom).max(0.0)).sqrt()
        };
        self.plugs.iter().map(of).fold(0.0, f64::max)
    }

    /// The largest speed of the plugs.
    pub(crate) fn plug_speed(&self) -> f64 {
        let of = |p: &Plug| p.rate.largest() / p.carries + p.way.speed();
        self.plugs.iter().map(of).fold(0.0, f64::max)
    }

    /// The velocities of the plugs that bring them from where they are at
    /// `t` to where they are at `t + dt`, and their openings at `t`; the
    /// largest speed.
    pub(crate) fn leads(&self, t: f64, dt: f64) -> (Leads, f64) {
        let mut out = Leads::default();
        let mut most = 0.0_f64;
        for (k, p) in self.plugs.iter().enumerate() {
            let (a, b) = (p.way.at(t), p.way.at(t + dt));
            let s = p.gone(t + dt) - p.gone(t);
            let v = [0, 1, 2].map(|d| (b[d] - a[d] + s * p.direction[d]) / dt);
            out.velocity[k] = v;
            out.at[k] = a;
            out.direction[k] = p.direction;
            most = most.max(dot(v, v).sqrt());
        }
        (out, most)
    }

    /// Whether a layer has to join a plug now.
    pub(crate) fn due(&self, t: f64) -> bool {
        (self.plugs.iter()).any(|p| p.beyond(p.gone(t), 0.5 * p.dx - p.depth) > p.layers)
    }

    /// The particles of the layers that are missing at a time.
    pub(crate) fn fresh(&mut self, t: f64) -> Vec<Fresh> {
        let mut out = Vec::new();
        for (k, p) in self.plugs.iter_mut().enumerate() {
            let (gone, at) = (p.gone(t), p.way.at(t));
            let until = p.beyond(gone, -p.depth).max(p.layers);
            for j in p.layers..until {
                let s = gone - (j as f64 + 0.5) * p.dx;
                out.extend(p.sites.iter().map(|r| Fresh {
                    x: [0, 1, 2].map(|d| at[d] + r[d] + s * p.direction[d]),
                    nozzle: k as u8 + 1,
                    fluid: p.fluid,
                    density: p.density,
                    temperature: p.temperature,
                    mass: p.mass,
                }));
            }
            p.layers = until;
        }
        out
    }

    /// The mass that has left the openings at a time, by whole layers, and
    /// the integral of the flows.
    pub(crate) fn poured(&self, t: f64) -> Poured {
        let mut out = Poured::default();
        for p in &self.plugs {
            out.poured += p.beyond(p.gone(t), 0.0) as f64 * p.sites.len() as f64 * p.mass;
            out.asked += p.rate.sum(t) * p.openings as f64;
        }
        out
    }

    /// The state for a restart file.
    pub(crate) fn state(&self, t: f64) -> Vec<Layers> {
        let of = |p: &Plug| Layers {
            name: p.name.clone(),
            layers: p.layers,
            gone: p.gone(t),
        };
        self.plugs.iter().map(of).collect()
    }

    /// Goes on from a restart file at its time.
    pub(crate) fn resume(&mut self, s: &[Layers], t: f64) -> Result<(), Error> {
        let bad = |m: String| Err(Error::new(codes::RESTART, m));
        if s.len() != self.plugs.len() {
            return bad(format!(
                "the restart file has {} nozzles, the case {}",
                s.len(),
                self.plugs.len()
            ));
        }
        for (p, s) in self.plugs.iter_mut().zip(s) {
            let gone = p.gone(t);
            if p.name != s.name || (gone - s.gone).abs() > 1e-9 * (gone.abs() + p.dx) {
                return bad(format!(
                    "the nozzle `{}` of the restart file is not the nozzle `{}` of the case, or its flow up to the restart is another one",
                    s.name, p.name
                ));
            }
            p.layers = s.layers;
        }
        Ok(())
    }
}

/// The layers of a nozzle in a restart file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Layers {
    /// Name of the nozzle.
    pub name: String,
    /// Layers made so far.
    pub layers: u64,
    /// How far the plug has gone (m).
    pub gone: f64,
}

impl Poured {
    /// With the mass that left: `left` from the masses of several fluids,
    /// else the number of particles that left.
    pub(crate) fn with_left(self, left: f64, lost: usize, mass: f64, fluids: bool) -> Self {
        Self {
            left: if fluids {
                left.max(0.0)
            } else {
                lost as f64 * mass
            },
            ..self
        }
    }
}

/// What has come out of the nozzles, and what has left the domain (kg; in
/// 2D per metre of depth).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
pub struct Poured {
    /// Liquid past the openings.
    pub poured: f64,
    /// The integral of the flows of the case, from which `poured` differs by
    /// less than a layer of particles of every nozzle.
    pub asked: f64,
    /// Liquid that left the domain.
    pub left: f64,
}

#[cfg(test)]
mod tests;
