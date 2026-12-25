//! Coil springs of beam elements and their force over the deflection
//! (relief valve plan, stage RV9).
//!
//! `helix` turns a `[[beams]]` line into a coil about it: the wire winds
//! `turns` times from `from` to `to` with a radius that runs linearly from
//! one end to the other (a cylinder, or a cone), in `elements` straight
//! beams of equal angle. Bending, torsion, shear and tension of the wire
//! follow from the beams, so the stiffness holds the terms that the text
//! book formula k = G d⁴/(8 D³ n) leaves out (the pitch, the direct shear,
//! ends that cannot turn), and a modal analysis gives the surge.
//!
//! ```toml
//! [[beams]]
//! name = "coil"
//! from = [0.0, 0.0, 0.0]      # the axis, at the wire's centre line
//! to = [0.0, 0.0, 0.12]
//! helix = { diameter = 0.10, end_diameter = 0.05, turns = 6 }
//! elements = 288
//! section = "wire"
//! material = "spring_steel"
//!
//! [spring_curve]
//! beam = "coil"
//! stroke = 0.06               # the largest deflection from the free length
//! points = 31
//! installed = 0.01            # the deflection at which the valve is shut
//! ```
//!
//! **The curve** ([`curve`]). The wire starts on a base plate, which holds
//! its first node; its last node moves towards the base with the plate that
//! the spring carries, without turning. Both plates are rigid planes without
//! friction: no node of the wire goes through them. The coils of a cone
//! that nest into each other land on the base one after another, the largest
//! first, and the spring gets stiffer with each: the characteristic of a
//! conical spring from the wire alone.
//!
//! The solution is exact in the deflection x. One factorisation gives the
//! flexibility S of the wire along the axis at its nodes; between two
//! events the contact forces are linear in x, S_AA λ = b_A(x) − w_A(x) on the
//! nodes A that touch, and the next event is the smallest x at which a free
//! node reaches a plate or a contact force falls to zero (the parametric
//! form of the linear complementarity problem, Cottle, Pang & Stone 1992).
//!
//! **Limits.** Small rotations: the equilibrium is that of the undeformed
//! coil, which is good while the pitch angle stays small. A coil does not
//! see its neighbour: in a cylinder, or a cone too slender to nest, coils
//! close on each other before they reach a plate. [`Curve::closing`] is the
//! deflection at which two coils first touch, and the curve ends there.

use crate::analysis::PIVOT_TOL;
use crate::beam::{cross, norm, scale, sub};
use crate::case::{self, BeamLine, Case, Shape};
use crate::ldlt::Ldlt;
use crate::model::DOFS;
use crate::{Error, codes};
use foehncraft_core::math;
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;

fn bad(msg: impl Into<String>) -> Error {
    Error::new(codes::CASE, msg.into())
}

/// `helix` of a `[[beams]]` line.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Helix {
    /// Mean diameter of the coil at `from` (m).
    pub diameter: f64,
    /// Mean diameter at `to` (m; default `diameter`: a cylinder).
    #[serde(default)]
    pub end_diameter: Option<f64>,
    /// Turns from `from` to `to`.
    pub turns: f64,
    /// Angle of the first node about the axis (degrees, default 0).
    #[serde(default)]
    pub start: f64,
    /// The wire winds clockwise seen against the axis (default false: a
    /// right-handed coil).
    #[serde(default)]
    pub left_handed: bool,
}

impl Helix {
    fn radii(&self) -> [f64; 2] {
        [
            0.5 * self.diameter,
            0.5 * self.end_diameter.unwrap_or(self.diameter),
        ]
    }
}

/// The unit axis of a coil and two directions across it.
fn axes(b: &BeamLine) -> [[f64; 3]; 3] {
    let a = sub(b.to, b.from);
    let e3 = scale(a, 1.0 / norm(a));
    let x = if e3[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let d = x[0] * e3[0] + x[1] * e3[1] + x[2] * e3[2];
    let across = sub(x, scale(e3, d));
    let e1 = scale(across, 1.0 / norm(across));
    [e1, cross(e3, e1), e3]
}

/// The nodes of a beam line: `elements` + 1 points of the straight line or
/// of its coil.
pub fn path(b: &BeamLine) -> Result<Vec<[f64; 3]>, Error> {
    if b.elements == 0 {
        return Err(bad(format!(
            "beam `{}`: `elements` must be at least 1",
            b.name
        )));
    }
    let along = sub(b.to, b.from);
    let line = |t: f64| -> [f64; 3] { std::array::from_fn(|d| b.from[d] + t * along[d]) };
    let share = |i: usize| i as f64 / b.elements as f64;
    let Some(h) = &b.helix else {
        let mut v: Vec<[f64; 3]> = (0..b.elements).map(|i| line(share(i))).collect();
        v.push(b.to);
        return Ok(v);
    };
    let what = |m: &str| bad(format!("beam `{}`: helix {m}", b.name));
    let [r0, r1] = h.radii();
    if !(r0 > 0.0 && r1 > 0.0 && r0.is_finite() && r1.is_finite()) {
        return Err(what("needs positive diameters"));
    }
    if !(h.turns > 0.0 && h.turns.is_finite()) {
        return Err(what("needs `turns` > 0"));
    }
    if norm(along) <= 0.0 {
        return Err(what("needs an axis: `from` and `to` are one point"));
    }
    if b.y_axis.is_some() {
        return Err(what("sets the local axes itself: remove `y_axis`"));
    }
    if (b.elements as f64) < 8.0 * h.turns {
        return Err(what(&format!(
            "of {} turns needs at least 8 elements per turn (`elements` is {})",
            h.turns, b.elements
        )));
    }
    let [e1, e2, _] = axes(b);
    let hand = if h.left_handed { -1.0 } else { 1.0 };
    Ok((0..=b.elements)
        .map(|i| {
            let t = share(i);
            let (r, x) = (r0 + t * (r1 - r0), line(t));
            let a = h.start.to_radians() + hand * TAU * h.turns * t;
            let (s, c) = (math::sin(a), math::cos(a));
            std::array::from_fn(|d| x[d] + r * (c * e1[d] + s * e2[d]))
        })
        .collect())
}

/// The direction from the axis of a coil to the middle of the element from
/// `p` to `q`: the local y axis of its section.
pub fn radius(b: &BeamLine, p: [f64; 3], q: [f64; 3]) -> [f64; 3] {
    let e3 = axes(b)[2];
    let m: [f64; 3] = std::array::from_fn(|d| 0.5 * (p[d] + q[d]) - b.from[d]);
    let z = m[0] * e3[0] + m[1] * e3[1] + m[2] * e3[2];
    sub(m, scale(e3, z))
}

/// `[spring_curve]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CurveKeys {
    /// The beam line with the coil.
    pub beam: String,
    /// The largest deflection from the free length (m).
    pub stroke: f64,
    /// Points of the curve, the free length included (default 21).
    #[serde(default = "points_default")]
    pub points: usize,
    /// The deflection of the installed spring at zero lift (m, default 0):
    /// the written `[[bodies.springs]]` table starts there.
    #[serde(default)]
    pub installed: f64,
}

fn points_default() -> usize {
    21
}

/// One point of the curve.
#[derive(Debug, Clone, Serialize)]
pub struct Point {
    /// Deflection from the free length (m).
    pub deflection: f64,
    /// Force on the moving plate (N).
    pub force: f64,
    /// Nodes that lie on the base and on the moving plate.
    pub landed: [usize; 2],
}

/// The curve of a coil.
#[derive(Debug, Clone, Serialize)]
pub struct Curve {
    /// The points.
    pub points: Vec<Point>,
    /// The deflection at which two coils touch each other (m), if they do
    /// within the stroke: the curve ends before it.
    pub closing: Option<f64>,
    /// The stiffness at the free length (N/m).
    pub stiffness: f64,
    /// k = G d⁴/(8 ∫ D³ dn) of the text books, round wire only (N/m).
    pub textbook: Option<f64>,
    /// Length of the wire (m) and its mass (kg).
    pub wire: [f64; 2],
    /// The share of the mass that moves with the plate: ∫ (w/x)² dm/m at
    /// the free length, w the deflection of the wire along the axis.
    pub mass_share: f64,
    /// Deflection of the installed spring (m).
    pub installed: f64,
    /// The nodes of the wire at each point (m).
    #[serde(skip)]
    pub shapes: Vec<Vec<[f64; 3]>>,
    /// Radius of the wire along the axis (m).
    pub half_height: f64,
}

/// The clearance between coils that lie above each other: the smallest
/// distance between two pieces of wire at least half a turn apart, less the
/// wire's height, over the node pairs whose radii differ by less than the
/// wire's width.
fn clearance(b: &BeamLine, x: &[[f64; 3]], width: f64, height: f64) -> f64 {
    let Some(h) = &b.helix else {
        return f64::INFINITY;
    };
    let [e1, e2, e3] = axes(b);
    let flat = |p: &[f64; 3]| {
        let q = sub(*p, b.from);
        let on = |e: [f64; 3]| q[0] * e[0] + q[1] * e[1] + q[2] * e[2];
        [on(e1), on(e2), on(e3)]
    };
    let y: Vec<[f64; 3]> = x.iter().map(flat).collect();
    let per_turn = b.elements as f64 / h.turns;
    let mut least = f64::INFINITY;
    for (i, p) in y.iter().enumerate() {
        // the wire one turn on, between its nodes
        let at = i as f64 + per_turn;
        let j = at.floor() as usize;
        if j + 1 >= y.len() {
            break;
        }
        let f = at - j as f64;
        let q: [f64; 3] = std::array::from_fn(|d| y[j][d] + f * (y[j + 1][d] - y[j][d]));
        let r = |p: &[f64; 3]| (p[0] * p[0] + p[1] * p[1]).sqrt();
        if (r(p) - r(&q)).abs() < width {
            least = least.min(q[2] - p[2] - height);
        }
    }
    least
}

/// The wire along its axis: what the nodes between its ends do there.
struct Axis {
    /// Height of each node over the base (m).
    height: Vec<f64>,
    /// Distance of the two plates at the free length (m).
    length: f64,
    /// Deflection of each node along the axis per deflection of the plate.
    unit: Vec<f64>,
    /// The displacements for a unit force along the axis on each node.
    answers: Vec<Vec<f64>>,
    nodes: Vec<usize>,
    e3: [f64; 3],
}

/// The nodes that touch from a deflection on: (node, on the moving plate,
/// force = a + b x along the axis).
struct Stretch {
    from: f64,
    contacts: Vec<(usize, bool, f64, f64)>,
}

struct Track(Vec<Stretch>);

impl Track {
    /// The contact forces along the axis at deflection `x` and the nodes on
    /// the base and on the moving plate.
    fn at(&self, x: f64) -> (Vec<(usize, f64)>, [usize; 2]) {
        let k = self.0.partition_point(|s| s.from <= x).max(1);
        let c = &self.0[k - 1].contacts;
        let on = c.iter().filter(|c| c.1).count();
        (
            c.iter().map(|&(i, _, a, b)| (i, a + b * x)).collect(),
            [c.len() - on, on],
        )
    }
}

/// Solves the symmetric positive definite S y = r for several right-hand
/// sides by Cholesky (S row by row); `None` if S is not positive definite.
fn cholesky<const R: usize>(n: usize, s: &mut [f64], r: &mut [[f64; R]]) -> Option<()> {
    for j in 0..n {
        for i in j..n {
            let mut v = s[i * n + j];
            for k in 0..j {
                v -= s[i * n + k] * s[j * n + k];
            }
            if i == j {
                if v.is_nan() || v <= 0.0 {
                    return None;
                }
                s[i * n + j] = v.sqrt();
            } else {
                s[i * n + j] = v / s[j * n + j];
            }
        }
    }
    for q in 0..R {
        for i in 0..n {
            let mut v = r[i][q];
            for k in 0..i {
                v -= s[i * n + k] * r[k][q];
            }
            r[i][q] = v / s[i * n + i];
        }
        for i in (0..n).rev() {
            let mut v = r[i][q];
            for k in i + 1..n {
                v -= s[k * n + i] * r[k][q];
            }
            r[i][q] = v / s[i * n + i];
        }
    }
    Some(())
}

impl Axis {
    /// The contacts for every deflection from 0 to `stroke`, event by event.
    fn track(&self, stroke: f64) -> Result<Track, Error> {
        let n = self.height.len();
        let flex: Vec<Vec<f64>> = self
            .answers
            .iter()
            .map(|u| {
                self.nodes
                    .iter()
                    .map(|&m| (0..3).map(|d| u[DOFS * m + d] * self.e3[d]).sum())
                    .collect()
            })
            .collect();
        // where a node stands on a plate: w = p + q x
        let bound = |i: usize, plate: bool| -> (f64, f64) {
            if plate {
                (self.length - self.height[i], -1.0)
            } else {
                (-self.height[i], 0.0)
            }
        };
        let tiny = 1e-12 * self.length;
        let mut active: Vec<(usize, bool)> = Vec::new();
        let mut out: Vec<Stretch> = Vec::new();
        let mut x = 0.0f64;
        for _ in 0..50 * n {
            let m = active.len();
            let mut s = vec![0.0; m * m];
            let mut r = vec![[0.0; 2]; m];
            for (a, &(i, plate)) in active.iter().enumerate() {
                for (b, &(j, _)) in active.iter().enumerate() {
                    s[a * m + b] = 0.5 * (flex[i][j] + flex[j][i]);
                }
                let (p, q) = bound(i, plate);
                r[a] = [p, q - self.unit[i]];
            }
            cholesky(m, &mut s, &mut r)
                .ok_or_else(|| bad("[spring_curve]: the contact forces have no unique solution"))?;
            let contacts: Vec<(usize, bool, f64, f64)> = active
                .iter()
                .zip(&r)
                .map(|(&(i, plate), r)| (i, plate, r[0], r[1]))
                .collect();
            // the next event: slack c + d x falls to zero
            let mut next: Option<(f64, usize, Option<bool>)> = None;
            let mut offer = |c: f64, d: f64, i: usize, what: Option<bool>| {
                if d < 0.0 {
                    let at = (-c / d).max(x);
                    if next.is_none_or(|(b, ..)| at < b - tiny) {
                        next = Some((at, i, what));
                    }
                }
            };
            for i in 0..n {
                if let Some(&(_, plate, a, b)) = contacts.iter().find(|c| c.0 == i) {
                    // the base pushes up, the plate down
                    let sign = if plate { -1.0 } else { 1.0 };
                    offer(sign * a, sign * b, i, None);
                    continue;
                }
                let (mut c, mut d) = (0.0, self.unit[i]);
                for &(j, _, a, b) in &contacts {
                    c += flex[j][i] * a;
                    d += flex[j][i] * b;
                }
                for plate in [false, true] {
                    let (p, q) = bound(i, plate);
                    let sign = if plate { -1.0 } else { 1.0 };
                    offer(sign * (c - p), sign * (d - q), i, Some(plate));
                }
            }
            if out.last().is_some_and(|s| s.from >= x) {
                out.pop();
            }
            out.push(Stretch { from: x, contacts });
            match next {
                Some((at, i, what)) if at <= stroke => {
                    x = at;
                    match what {
                        Some(plate) => active.push((i, plate)),
                        None => active.retain(|a| a.0 != i),
                    }
                }
                _ => return Ok(Track(out)),
            }
        }
        Err(bad(format!(
            "[spring_curve]: the contacts do not settle at a deflection of {x:.6e} m"
        )))
    }
}

/// The force of the coil of `[spring_curve]` over its deflection.
pub fn curve(case: &Case) -> Result<Curve, Error> {
    let keys = case
        .spring_curve
        .as_ref()
        .ok_or_else(|| bad("the case has no `[spring_curve]`"))?;
    let b = case
        .beams
        .iter()
        .find(|b| b.name == keys.beam)
        .ok_or_else(|| bad(format!("[spring_curve] beam: no `{}`", keys.beam)))?;
    let h = b
        .helix
        .as_ref()
        .ok_or_else(|| bad(format!("[spring_curve] beam: `{}` has no `helix`", b.name)))?;
    if case.beams.len() != 1 || !case.plates.is_empty() || !case.solids.is_empty() {
        return Err(bad(
            "[spring_curve] takes the coil alone: no other beams, plates or solids",
        ));
    }
    if !(case.supports.is_empty() && case.clamps.is_empty() && case.contacts.is_empty()) {
        return Err(bad(
            "[spring_curve] holds the ends of the coil itself: remove the supports, clamps and \
             contacts",
        ));
    }
    let length = norm(sub(b.to, b.from));
    if !(keys.stroke > 0.0 && keys.stroke < length) {
        return Err(bad(format!(
            "[spring_curve] stroke must lie between 0 and the length of the axis ({length} m)"
        )));
    }
    if keys.points < 2 || !(keys.installed >= 0.0 && keys.installed < keys.stroke) {
        return Err(bad(
            "[spring_curve] needs at least 2 `points` and `installed` from 0 to `stroke`",
        ));
    }
    let sec = case
        .sections
        .get(&b.section)
        .ok_or_else(|| bad(format!("beam `{}`: no section `{}`", b.name, b.section)))?;
    let (width, height) = match sec.shape {
        Shape::Rectangle => (sec.width, sec.thickness),
        _ => (sec.diameter, sec.diameter),
    };
    let (Some(width), Some(height)) = (width, height) else {
        return Err(bad(
            "[spring_curve] needs a `circle` or `rectangle` section: the plates touch its face",
        ));
    };
    let built = case::build(case)?;
    let mut model = built.model;
    let e3 = axes(b)[2];
    let last = model.nodes.len() - 1;
    // `build` puts the two ends first: the nodes in the order of the wire
    let mut order = vec![model.beams[0].nodes[0]];
    order.extend(model.beams.iter().map(|e| e.nodes[1]));
    let (first, end) = (order[0], order[last]);
    for n in [first, end] {
        for d in 0..DOFS {
            model.fixed[DOFS * n + d] = true;
        }
    }
    // a unit deflection of the moving end: no contact
    model.prescribed = (0..3).map(|d| (DOFS * end + d, -e3[d])).collect();
    let sys = model.assemble();
    let factor = Ldlt::factor(&sys.k, PIVOT_TOL).map_err(|z| {
        Error::new(
            codes::SINGULAR,
            format!(
                "the stiffness of the coil is singular (pivot {:.3e})",
                z.pivot
            ),
        )
    })?;
    let unit = sys.expand(&factor.solve(&sys.f));
    let ku = sys.k_all.apply(&unit);
    let along = |u: &[f64], n: usize| (0..3).map(|d| u[DOFS * n + d] * e3[d]).sum::<f64>();
    let stiffness = -along(&ku, end);
    let wire_axis = Axis {
        height: order[1..last]
            .iter()
            .map(|&n| {
                let q = sub(model.nodes[n], b.from);
                q[0] * e3[0] + q[1] * e3[1] + q[2] * e3[2]
            })
            .collect(),
        length,
        unit: order[1..last].iter().map(|&n| along(&unit, n)).collect(),
        // a unit force along the axis on each node between the ends
        answers: order[1..last]
            .iter()
            .map(|&n| {
                let mut f = vec![0.0; sys.free.len()];
                for d in 0..3 {
                    if let Some(i) = sys.map[DOFS * n + d] {
                        f[i] = e3[d];
                    }
                }
                sys.expand_zero(&factor.solve(&f))
            })
            .collect(),
        nodes: order[1..last].to_vec(),
        e3,
    };
    let track = wire_axis.track(keys.stroke)?;
    let solve = |x: f64| -> (Vec<f64>, Point) {
        let (forces, landed) = track.at(x);
        let mut u: Vec<f64> = unit.iter().map(|v| v * x).collect();
        let mut force = stiffness * x;
        for &(k, l) in &forces {
            for (u, a) in u.iter_mut().zip(&wire_axis.answers[k]) {
                *u += l * a;
            }
            // Betti: what a force on the wire adds at the held end; and the
            // plate feels the nodes that lie on it
            force += -wire_axis.unit[k] * l + (-l).max(0.0);
        }
        (
            u,
            Point {
                deflection: x,
                force,
                landed,
            },
        )
    };
    let (mut wire, mut share) = (0.0, 0.0);
    for e in &model.beams {
        let (p, q) = (along(&unit, e.nodes[0]), along(&unit, e.nodes[1]));
        wire += e.len;
        share += e.len * (p * p + p * q + q * q) / 3.0;
    }
    let props = &model.props[model.beams[0].props];
    let mass = wire * props.density * props.area;
    let textbook = (sec.shape == Shape::Circle).then(|| {
        let [r0, r1] = h.radii().map(|r| 2.0 * r);
        // the mean of D³ along the turns of a cone
        let cube = 0.25 * (r0 + r1) * (r0 * r0 + r1 * r1);
        props.shear * height.powi(4) / (8.0 * cube * h.turns)
    });
    let rest: Vec<[f64; 3]> = order.iter().map(|&n| model.nodes[n]).collect();
    if clearance(b, &rest, width, height) <= 0.0 {
        return Err(bad(format!(
            "beam `{}`: the coils touch each other at the free length: fewer `turns`, a thinner \
             wire or a longer axis",
            b.name
        )));
    }
    let mut out = Curve {
        points: vec![Point {
            deflection: 0.0,
            force: 0.0,
            landed: [0, 0],
        }],
        closing: None,
        stiffness,
        textbook,
        wire: [wire, mass],
        mass_share: share / wire,
        installed: keys.installed,
        shapes: vec![rest.clone()],
        half_height: 0.5 * height,
    };
    let shape = |u: &[f64]| -> Vec<[f64; 3]> {
        order
            .iter()
            .zip(&rest)
            .map(|(&n, x)| std::array::from_fn(|d| x[d] + u[DOFS * n + d]))
            .collect()
    };
    let step = keys.stroke / (keys.points - 1) as f64;
    for i in 1..keys.points {
        let x = step * i as f64;
        let (u, p) = solve(x);
        let s = shape(&u);
        if clearance(b, &s, width, height) < 0.0 {
            // the coils close between this point and the last one
            let (mut lo, mut hi) = (x - step, x);
            for _ in 0..20 {
                let mid = 0.5 * (lo + hi);
                let (u, _) = solve(mid);
                if clearance(b, &shape(&u), width, height) < 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let (u, p) = solve(lo);
            if lo > x - step {
                out.points.push(p);
                out.shapes.push(shape(&u));
            }
            out.closing = Some(lo);
            break;
        }
        out.points.push(p);
        out.shapes.push(s);
    }
    Ok(out)
}

impl Curve {
    /// The points as a table: deflection (m), force (N), nodes on the base
    /// and on the plate.
    pub fn to_csv(&self) -> String {
        use std::fmt::Write;
        let mut s = String::from("deflection,force,on_base,on_plate\n");
        for p in &self.points {
            let _ = writeln!(
                s,
                "{:.9e},{:.9e},{},{}",
                p.deflection, p.force, p.landed[0], p.landed[1]
            );
        }
        s
    }

    /// The force at a deflection, linear between the points.
    pub fn at(&self, x: f64) -> f64 {
        let k = self
            .points
            .partition_point(|p| p.deflection <= x)
            .clamp(1, self.points.len() - 1);
        let (a, b) = (&self.points[k - 1], &self.points[k]);
        a.force + (x - a.deflection) / (b.deflection - a.deflection) * (b.force - a.force)
    }

    /// The spring of a body (`[[bodies.springs]]`, type `table`) with the
    /// lift from the installed length on.
    pub fn to_spring(&self, name: &str) -> String {
        let mut x = vec![0.0];
        let mut f = vec![self.at(self.installed)];
        for p in &self.points {
            let d = p.deflection - self.installed;
            if d > 1e-9 * self.points[self.points.len() - 1].deflection {
                x.push(d);
                f.push(p.force);
            }
        }
        let list = |v: &[f64]| {
            v.iter()
                .map(|v| format!("{v:.6e}"))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let block = match self.closing {
            Some(c) => format!("block = {:.6e}\n", c - self.installed),
            None => String::new(),
        };
        format!(
            "# written by structure.coilcurve: the lift from the installed length on\n\
             [[bodies.springs]]\nname = \"{name}\"\ntype = \"table\"\ndeflection = [{}]\nforce = [{}]\n\
             interpolation = \"monotone-cubic\"\n{block}mass = {:.6e}\nmass_share = {:.4}\n",
            list(&x),
            list(&f),
            self.wire[1],
            self.mass_share
        )
    }
}
