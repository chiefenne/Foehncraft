//! The spring library of a 1-DOF body (RV1, R4 of the relief valve plan):
//! force laws built from named elements and combined in series and in
//! parallel.
//!
//! Every law is a force F (N, or N·m for a hinged body) that pushes the body
//! back to its seat, as a function of the lift `x` (m, or rad) from the
//! seat. An elastic element sees a deflection `s` measured from its
//! installed state (`s = x - gap` when it sits directly in the body's
//! parallel law); its force at `s = 0` is its preload.
//!
//! | `type` | Keys | Law |
//! |---|---|---|
//! | `linear` | `k`, `preload` or `free_length` + `installed_length`, `solid_length` | `F = P + k s` |
//! | `progressive` | `rates`, `knees`, `preload` | piecewise linear: rate `rates[i]` between the knees |
//! | `conical` | `wire`, `diameters`, `coils`, `shear_modulus`, `pitch_gap` or `free_length` + `solid_length`, `installed` | analytic conical spring, coils bottom from the large end on |
//! | `table` | `deflection`, `force`, `interpolation` | measured or computed points |
//! | `expression` | `force` | `F(x, v, t)`, any expression of the case |
//! | `damper` | `damping` | `F = c v` |
//! | `friction` | `force` | Coulomb friction, sticks below it |
//!
//! Every elastic element takes `gap` (it touches after that lift) and
//! `block` (the deflection at which it is solid: a hard stop of the body).
//! A series stack holds only elastic elements (and nested stacks of them);
//! dampers, friction and expressions sit in the body's parallel law.

use crate::{Error, codes};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;

/// A compiled force expression `F(x, v, t)`.
pub type ForceFn = Arc<dyn Fn(f64, f64, f64) -> f64 + Send + Sync>;

/// The compiler of force expressions: `(key, source)` to a function of
/// lift, velocity and time. The solver's expression compiler (D53) is
/// handed in by the caller, so that this crate needs no flow crate.
pub type Compiler<'a> = dyn Fn(&str, &str) -> Result<ForceFn, Error> + 'a;

fn bad(key: &str, msg: impl std::fmt::Display) -> Error {
    Error::new(codes::BODY, format!("{key}: {msg}"))
}

/// `force` of a spring element: a number (friction), an expression
/// (expression) or a list of points (table).
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
#[serde(untagged)]
pub enum ForceKey {
    /// A number.
    Number(f64),
    /// An expression.
    Text(String),
    /// A list.
    List(Vec<f64>),
}

/// `[[bodies.springs]]`: one named element of the spring law.
#[derive(Debug, Clone, Default, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ElementSection {
    /// Name, used by `spring_law`.
    pub name: String,
    /// `linear`, `progressive`, `conical`, `table`, `expression`,
    /// `damper` or `friction`.
    #[serde(rename = "type")]
    pub kind: String,
    /// Lift at which an elastic element starts to touch (default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap: Option<f64>,
    /// Deflection at which an elastic element is solid (a hard stop).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub block: Option<f64>,
    /// Stiffness of a linear spring (N/m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub k: Option<f64>,
    /// Force at zero deflection (N).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preload: Option<f64>,
    /// Free length (m): with `installed_length` the preload of a linear
    /// spring, with `solid_length` the pitch gap of a conical one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_length: Option<f64>,
    /// Installed length of a linear spring (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub installed_length: Option<f64>,
    /// Solid (block) length (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid_length: Option<f64>,
    /// Rates of a progressive spring (N/m), one more than `knees`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rates: Option<Vec<f64>>,
    /// Deflections (m) where the rate of a progressive spring changes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub knees: Option<Vec<f64>>,
    /// Wire diameter of a conical spring (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wire: Option<f64>,
    /// Mean coil diameters at the two ends of a conical spring (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diameters: Option<[f64; 2]>,
    /// Active coils of a conical spring.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coils: Option<f64>,
    /// Shear modulus of the wire (Pa).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shear_modulus: Option<f64>,
    /// Axial clearance between two coils of a conical spring at free
    /// length (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pitch_gap: Option<f64>,
    /// Deflection of a conical spring when installed (m, default 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub installed: Option<f64>,
    /// Deflections of a table (m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deflection: Option<Vec<f64>>,
    /// Forces of a table, the expression of an expression element, the
    /// Coulomb force of a friction element.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub force: Option<ForceKey>,
    /// `linear` (default) or `monotone-cubic` interpolation of a table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interpolation: Option<String>,
    /// Viscous damping coefficient (N·s/m).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<f64>,
    /// Mass of an elastic element (kg; per metre depth in 2D). A share of
    /// it moves with the body (see `mass_share`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass: Option<f64>,
    /// The share of `mass` that counts as moving with the body (default:
    /// 1/3, Rayleigh's share of a spring whose coils deflect evenly; a
    /// conical spring computes its own from its coils).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_share: Option<f64>,
}

impl ElementSection {
    /// The names of the keys that are set.
    fn set_keys(&self) -> Vec<&'static str> {
        let mut v = Vec::new();
        macro_rules! key {
            ($($f:ident),*) => { $( if self.$f.is_some() { v.push(stringify!($f)); } )* };
        }
        key!(
            gap,
            block,
            k,
            preload,
            free_length,
            installed_length,
            solid_length,
            rates,
            knees,
            wire,
            diameters,
            coils,
            shear_modulus,
            pitch_gap,
            installed,
            deflection,
            force,
            interpolation,
            damping,
            mass,
            mass_share
        );
        v
    }
}

/// `spring_law`: how the elements combine. A name, or a list in parallel
/// or in series; lists nest.
#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
#[serde(untagged)]
pub enum Law {
    /// One element.
    Name(String),
    /// Elements side by side: the forces add.
    Parallel {
        /// The members.
        parallel: Vec<Law>,
    },
    /// Elements one after another: the deflections add.
    Series {
        /// The members.
        series: Vec<Law>,
    },
}

/// An analytic conical (or cylindrical) compression spring.
///
/// A coil at mean radius R deflects `64 F R³ / (G d⁴)` per turn until its
/// clearance `g` is closed. With R growing linearly over the coils, the
/// coils with `R > R* = (g G d⁴ / (64 F))^(1/3)` lie solid, so
///
/// `δ(F) = n / (R₂ - R₁) · [16 F (R_c⁴ - R₁⁴) / (G d⁴) + g (R₂ - R_c)]`,
/// `R_c = clamp(R*, R₁, R₂)`,
///
/// which is `8 F D³ n / (G d⁴)` for a cylindrical spring before block and
/// `n g` once every coil is solid (Wahl, *Mechanical Springs*, 1963,
/// chapter on conical springs; continuous coil model).
#[derive(Debug, Clone, PartialEq)]
pub struct Conical {
    /// Small mean radius (m).
    pub r1: f64,
    /// Large mean radius (m).
    pub r2: f64,
    /// Active coils.
    pub n: f64,
    /// Clearance per coil (m).
    pub g: f64,
    /// 64 / (G d⁴).
    pub c: f64,
    /// Deflection when installed (m).
    pub s0: f64,
}

impl Conical {
    /// Deflection from free length at force `f`.
    pub fn delta(&self, f: f64) -> f64 {
        if f <= 0.0 {
            return 0.0;
        }
        let (r1, r2, n, g, c) = (self.r1, self.r2, self.n, self.g, self.c);
        if r2 - r1 <= 1e-12 * r2 {
            return (n * c * f * r1 * r1 * r1).min(n * g);
        }
        let rs = (g / (c * f)).cbrt();
        let rc = rs.clamp(r1, r2);
        n / (r2 - r1) * (c * f * (rc.powi(4) - r1.powi(4)) / 4.0 + g * (r2 - rc))
    }

    /// The share of the spring's mass that moves with its end, with the
    /// large end on the fixed base: a coil at radius R deflects in
    /// proportion to R³ and weighs in proportion to R, so the coil at
    /// position s (0 at the base) moves u(s)/x = ∫₀ˢ R³ / ∫₀ⁿ R³ of the end
    /// and the share is ∫ R (u/x)² ds / ∫ R ds (Rayleigh's method with the
    /// static deflection shape; 1/3 for a cylindrical spring).
    pub fn mass_share(&self) -> f64 {
        let m = 400;
        let r = |s: f64| self.r2 + (self.r1 - self.r2) * s;
        let mut cum = vec![0.0; m + 1];
        for i in 0..m {
            let a = r((i as f64) / m as f64);
            let b = r((i as f64 + 1.0) / m as f64);
            cum[i + 1] = cum[i] + 0.5 * (a.powi(3) + b.powi(3));
        }
        let total = cum[m];
        let (mut num, mut den) = (0.0, 0.0);
        for i in 0..m {
            let rm = r((i as f64 + 0.5) / m as f64);
            let u = 0.5 * (cum[i] + cum[i + 1]) / total;
            num += rm * u * u;
            den += rm;
        }
        num / den
    }

    /// The force at which every coil is solid.
    pub fn full(&self) -> f64 {
        self.g / (self.c * self.r1.powi(3))
    }

    /// The force at the deflection `d` from free length (by bisection on
    /// the monotone `delta`).
    pub fn force_at(&self, d: f64) -> f64 {
        if d <= 0.0 {
            return 0.0;
        }
        let full = self.full();
        if d >= self.n * self.g {
            return full;
        }
        let (mut lo, mut hi) = (0.0, full);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if self.delta(mid) < d {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// A table spring.
#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// Deflections, increasing.
    pub s: Vec<f64>,
    /// Forces.
    pub f: Vec<f64>,
    /// Hermite slopes (monotone cubic), empty for linear.
    pub m: Vec<f64>,
}

impl Table {
    fn new(s: Vec<f64>, f: Vec<f64>, cubic: bool) -> Self {
        let m = if cubic {
            fritsch_carlson(&s, &f)
        } else {
            Vec::new()
        };
        Self { s, f, m }
    }

    fn eval(&self, x: f64) -> f64 {
        let (s, f) = (&self.s, &self.f);
        let n = s.len();
        if x <= s[0] {
            let k = (f[1] - f[0]) / (s[1] - s[0]);
            return f[0] + k * (x - s[0]);
        }
        if x >= s[n - 1] {
            let k = (f[n - 1] - f[n - 2]) / (s[n - 1] - s[n - 2]);
            return f[n - 1] + k * (x - s[n - 1]);
        }
        let i = s.partition_point(|&v| v <= x).saturating_sub(1).min(n - 2);
        let h = s[i + 1] - s[i];
        let u = (x - s[i]) / h;
        if self.m.is_empty() {
            return f[i] + u * (f[i + 1] - f[i]);
        }
        let (u2, u3) = (u * u, u * u * u);
        let h00 = 2.0 * u3 - 3.0 * u2 + 1.0;
        let h10 = u3 - 2.0 * u2 + u;
        let h01 = -2.0 * u3 + 3.0 * u2;
        let h11 = u3 - u2;
        h00 * f[i] + h10 * h * self.m[i] + h01 * f[i + 1] + h11 * h * self.m[i + 1]
    }
}

/// Slopes of the monotone cubic Hermite interpolation (Fritsch and
/// Carlson, SIAM J. Numer. Anal. 17, 1980).
fn fritsch_carlson(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let d: Vec<f64> = (0..n - 1)
        .map(|i| (y[i + 1] - y[i]) / (x[i + 1] - x[i]))
        .collect();
    let mut m = vec![0.0; n];
    m[0] = d[0];
    m[n - 1] = d[n - 2];
    for i in 1..n - 1 {
        m[i] = if d[i - 1] * d[i] <= 0.0 {
            0.0
        } else {
            0.5 * (d[i - 1] + d[i])
        };
    }
    for i in 0..n - 1 {
        if d[i] == 0.0 {
            m[i] = 0.0;
            m[i + 1] = 0.0;
            continue;
        }
        let a = m[i] / d[i];
        let b = m[i + 1] / d[i];
        let r = a * a + b * b;
        if r > 9.0 {
            let t = 3.0 / r.sqrt();
            m[i] = t * a * d[i];
            m[i + 1] = t * b * d[i];
        }
    }
    m
}

/// The force law of one elastic element in its own deflection `s >= 0`.
#[derive(Debug, Clone, PartialEq)]
pub enum Elastic {
    /// `F = p + k s`.
    Linear {
        /// Stiffness.
        k: f64,
        /// Preload.
        p: f64,
    },
    /// Piecewise linear from the preload.
    Progressive {
        /// Preload.
        p: f64,
        /// Rates.
        rates: Vec<f64>,
        /// Knees.
        knees: Vec<f64>,
    },
    /// Analytic conical spring.
    Conical(Conical),
    /// Table.
    Table(Table),
}

impl Elastic {
    /// Force at deflection `s` (from the installed state).
    pub fn force(&self, s: f64) -> f64 {
        let s = s.max(0.0);
        match self {
            Elastic::Linear { k, p } => p + k * s,
            Elastic::Progressive { p, rates, knees } => {
                let mut f = *p;
                let mut from = 0.0;
                for (i, r) in rates.iter().enumerate() {
                    let to = knees.get(i).copied().unwrap_or(f64::INFINITY);
                    if s <= to {
                        return f + r * (s - from);
                    }
                    f += r * (to - from);
                    from = to;
                }
                f
            }
            Elastic::Conical(c) => c.force_at(c.s0 + s),
            Elastic::Table(t) => t.eval(s),
        }
    }

    /// Largest deflection the law allows by itself (the conical spring is
    /// solid there).
    fn own_block(&self) -> Option<f64> {
        match self {
            Elastic::Conical(c) => Some((c.n * c.g - c.s0).max(0.0)),
            _ => None,
        }
    }
}

/// A node of the compiled spring law.
#[derive(Clone)]
pub enum Node {
    /// An elastic element.
    Elastic {
        /// Name.
        name: String,
        /// Law.
        law: Elastic,
        /// Lift before it touches.
        gap: f64,
        /// Deflection at block (from the installed state).
        block: Option<f64>,
        /// Mass of the element (kg).
        mass: f64,
        /// The share of it that moves with the body.
        share: f64,
    },
    /// A viscous damper.
    Damper {
        /// Name.
        name: String,
        /// Coefficient.
        c: f64,
    },
    /// Coulomb friction.
    Friction {
        /// Name.
        name: String,
        /// Friction force.
        f: f64,
    },
    /// An expression `F(x, v, t)`.
    Expression {
        /// Name.
        name: String,
        /// The function.
        f: ForceFn,
    },
    /// Forces add.
    Parallel(Vec<Node>),
    /// Deflections add.
    Series(Vec<Node>),
}

impl std::fmt::Debug for Node {
    fn fmt(&self, fm: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Node::Elastic { name, .. } => write!(fm, "elastic {name}"),
            Node::Damper { name, .. } => write!(fm, "damper {name}"),
            Node::Friction { name, .. } => write!(fm, "friction {name}"),
            Node::Expression { name, .. } => write!(fm, "expression {name}"),
            Node::Parallel(v) => write!(fm, "parallel {v:?}"),
            Node::Series(v) => write!(fm, "series {v:?}"),
        }
    }
}

/// The forces of a law at one state.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LawForces {
    /// Elastic force (springs, tables, conical).
    pub spring: f64,
    /// Viscous damper force.
    pub damper: f64,
    /// Force of the expressions.
    pub expression: f64,
    /// Sum of the Coulomb friction forces (a magnitude).
    pub friction: f64,
}

impl Node {
    fn is_static(&self) -> bool {
        match self {
            Node::Elastic { .. } => true,
            Node::Parallel(v) | Node::Series(v) => v.iter().all(Node::is_static),
            _ => false,
        }
    }

    /// Elastic force at deflection `s`.
    fn force_static(&self, s: f64) -> f64 {
        match self {
            Node::Elastic {
                law, gap, block, ..
            } => {
                // an element with a gap touches only after it; one without
                // keeps its preload below the seat too (the integrator's
                // trial stages may step there)
                if *gap > 0.0 && s < *gap {
                    0.0
                } else {
                    let d = s - gap;
                    law.force(block.map_or(d, |b| d.min(b)))
                }
            }
            Node::Parallel(v) => v.iter().map(|n| n.force_static(s)).sum(),
            Node::Series(v) => series_force(v, s),
            _ => 0.0,
        }
    }

    /// Deflection of a static node at force `f` (the inverse of
    /// `force_static`, saturated at the block).
    fn deflection(&self, f: f64) -> f64 {
        match self {
            Node::Elastic { .. } | Node::Parallel(_) => {
                let hi = self.block().unwrap_or(f64::INFINITY);
                if self.force_static(0.0) >= f {
                    return 0.0;
                }
                // bracket the deflection
                let mut b = if hi.is_finite() { hi } else { 1e-3 };
                if !hi.is_finite() {
                    let mut i = 0;
                    while self.force_static(b) < f && i < 200 {
                        b *= 2.0;
                        i += 1;
                    }
                } else if self.force_static(b) < f {
                    return b;
                }
                let (mut lo, mut up) = (0.0, b);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + up);
                    if mid <= lo || mid >= up {
                        break;
                    }
                    if self.force_static(mid) < f {
                        lo = mid;
                    } else {
                        up = mid;
                    }
                }
                0.5 * (lo + up)
            }
            Node::Series(v) => v.iter().map(|n| n.deflection(f)).sum(),
            _ => 0.0,
        }
    }

    /// The moving mass of the elastic elements: Σ share · mass, and
    /// Σ mass (their weight, of which half rests on the body).
    pub fn masses(&self) -> (f64, f64) {
        match self {
            Node::Elastic { mass, share, .. } => (share * mass, *mass),
            Node::Parallel(v) | Node::Series(v) => v
                .iter()
                .map(Node::masses)
                .fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1)),
            _ => (0.0, 0.0),
        }
    }

    /// The deflection at which the node is solid.
    pub fn block(&self) -> Option<f64> {
        match self {
            Node::Elastic { gap, block, .. } => block.map(|b| gap + b),
            Node::Parallel(v) => v.iter().filter_map(Node::block).reduce(f64::min),
            Node::Series(v) => v.iter().map(Node::block).sum(),
            _ => None,
        }
    }

    fn collect(&self, s: f64, v: f64, t: f64, out: &mut LawForces) {
        match self {
            Node::Damper { c, .. } => out.damper += c * v,
            Node::Friction { f, .. } => out.friction += f,
            Node::Expression { f, .. } => out.expression += f(s, v, t),
            Node::Parallel(list) => {
                for n in list {
                    n.collect(s, v, t, out);
                }
            }
            n => out.spring += n.force_static(s),
        }
    }
}

/// Force of a series stack at total deflection `s`: the force `F` with
/// `Σ s_i(F) = s` (bisection; the stack's preload is its smallest member
/// preload).
fn series_force(v: &[Node], s: f64) -> f64 {
    let total = |f: f64| -> f64 { v.iter().map(|n| n.deflection(f)).sum() };
    let mut lo = v
        .iter()
        .map(|n| n.force_static(0.0))
        .fold(f64::INFINITY, f64::min)
        .max(0.0);
    if s <= 0.0 || !lo.is_finite() {
        return if lo.is_finite() { lo } else { 0.0 };
    }
    let mut hi = lo.max(1.0);
    let mut i = 0;
    while total(hi) < s && i < 400 {
        lo = hi;
        hi *= 2.0;
        i += 1;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if total(mid) < s {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The compiled spring law of a body.
#[derive(Debug, Clone)]
pub struct SpringLaw {
    /// The root (a parallel node).
    pub root: Node,
}

impl SpringLaw {
    /// No springs at all.
    pub fn none() -> Self {
        Self {
            root: Node::Parallel(Vec::new()),
        }
    }

    /// Builds the law from the elements and `spring_law` (default: all
    /// elements in parallel). `key` names the body in messages.
    pub fn build(
        key: &str,
        elements: &[ElementSection],
        law: Option<&Law>,
        compile: &Compiler<'_>,
    ) -> Result<Self, Error> {
        let mut by_name: BTreeMap<&str, &ElementSection> = BTreeMap::new();
        for e in elements {
            if by_name.insert(e.name.as_str(), e).is_some() {
                return Err(bad(
                    &format!("{key}.springs"),
                    format!("two elements are named `{}`", e.name),
                ));
            }
        }
        let default = Law::Parallel {
            parallel: elements.iter().map(|e| Law::Name(e.name.clone())).collect(),
        };
        let law = law.unwrap_or(&default);
        let mut used = BTreeMap::new();
        let root = build_node(key, law, &by_name, &mut used, compile, true)?;
        for e in elements {
            if !used.contains_key(e.name.as_str()) {
                return Err(bad(
                    &format!("{key}.spring_law"),
                    format!("element `{}` is not used", e.name),
                ));
            }
        }
        let root = match root {
            Node::Parallel(_) => root,
            n => Node::Parallel(vec![n]),
        };
        Ok(Self { root })
    }

    /// The forces at lift `x`, velocity `v`, time `t`.
    pub fn forces(&self, x: f64, v: f64, t: f64) -> LawForces {
        let mut out = LawForces::default();
        self.root.collect(x, v, t, &mut out);
        out
    }

    /// The elastic force alone at lift `x`.
    pub fn spring(&self, x: f64) -> f64 {
        self.root.force_static(x)
    }

    /// The lift at which the law is solid (a hard stop), if any.
    pub fn block(&self) -> Option<f64> {
        self.root.block()
    }

    /// The effective moving mass of the springs (Σ share · mass) and their
    /// whole mass (kg).
    pub fn masses(&self) -> (f64, f64) {
        self.root.masses()
    }

    /// True when the law has an expression element (its energy is not a
    /// potential).
    pub fn has_expression(&self) -> bool {
        fn any(n: &Node) -> bool {
            match n {
                Node::Expression { .. } => true,
                Node::Parallel(v) | Node::Series(v) => v.iter().any(any),
                _ => false,
            }
        }
        any(&self.root)
    }
}

fn build_node(
    key: &str,
    law: &Law,
    by_name: &BTreeMap<&str, &ElementSection>,
    used: &mut BTreeMap<String, ()>,
    compile: &Compiler<'_>,
    top: bool,
) -> Result<Node, Error> {
    match law {
        Law::Name(n) => {
            let e = by_name.get(n.as_str()).ok_or_else(|| {
                bad(
                    &format!("{key}.spring_law"),
                    format!(
                        "no element `{n}` in [[{key}.springs]] (elements: {})",
                        by_name.keys().copied().collect::<Vec<_>>().join(", ")
                    ),
                )
            })?;
            if used.insert(n.clone(), ()).is_some() {
                return Err(bad(
                    &format!("{key}.spring_law"),
                    format!("element `{n}` is used twice"),
                ));
            }
            element(&format!("{key}.springs.{n}"), e, compile, top)
        }
        Law::Parallel { parallel } => {
            let v = parallel
                .iter()
                .map(|l| build_node(key, l, by_name, used, compile, top))
                .collect::<Result<Vec<_>, _>>()?;
            if !top && !v.iter().all(Node::is_static) {
                return Err(bad(
                    &format!("{key}.spring_law"),
                    "a parallel group inside a series stack holds only elastic elements",
                ));
            }
            Ok(Node::Parallel(v))
        }
        Law::Series { series } => {
            if series.is_empty() {
                return Err(bad(&format!("{key}.spring_law"), "an empty series"));
            }
            let v = series
                .iter()
                .map(|l| build_node(key, l, by_name, used, compile, false))
                .collect::<Result<Vec<_>, _>>()?;
            if !v.iter().all(Node::is_static) {
                return Err(bad(
                    &format!("{key}.spring_law"),
                    "a series stack holds only elastic elements (linear, progressive, conical, table); dampers, friction and expressions go in parallel",
                ));
            }
            Ok(Node::Series(v))
        }
    }
}

fn positive(key: &str, name: &str, v: Option<f64>) -> Result<f64, Error> {
    match v {
        Some(x) if x.is_finite() && x > 0.0 => Ok(x),
        Some(x) => Err(bad(key, format!("`{name}` = {x} must be positive"))),
        None => Err(bad(key, format!("needs `{name}`"))),
    }
}

fn non_negative(key: &str, name: &str, v: Option<f64>) -> Result<f64, Error> {
    match v {
        Some(x) if x.is_finite() && x >= 0.0 => Ok(x),
        Some(x) => Err(bad(key, format!("`{name}` = {x} must not be negative"))),
        None => Ok(0.0),
    }
}

/// Builds one element.
fn element(
    key: &str,
    e: &ElementSection,
    compile: &Compiler<'_>,
    top: bool,
) -> Result<Node, Error> {
    let allowed: &[&str] = match e.kind.as_str() {
        "linear" => &[
            "gap",
            "block",
            "k",
            "preload",
            "free_length",
            "installed_length",
            "solid_length",
            "mass",
            "mass_share",
        ],
        "progressive" => &[
            "gap",
            "block",
            "rates",
            "knees",
            "preload",
            "mass",
            "mass_share",
        ],
        "conical" => &[
            "gap",
            "block",
            "wire",
            "diameters",
            "coils",
            "shear_modulus",
            "pitch_gap",
            "free_length",
            "solid_length",
            "installed",
            "mass",
            "mass_share",
        ],
        "table" => &[
            "gap",
            "block",
            "deflection",
            "force",
            "interpolation",
            "mass",
            "mass_share",
        ],
        "expression" => &["force"],
        "damper" => &["damping"],
        "friction" => &["force"],
        other => {
            return Err(bad(
                key,
                format!(
                    "unknown type `{other}` (linear, progressive, conical, table, expression, damper, friction)"
                ),
            ));
        }
    };
    for k in e.set_keys() {
        if !allowed.contains(&k) {
            return Err(bad(
                key,
                format!(
                    "`{k}` is not a key of a `{}` element (keys: {})",
                    e.kind,
                    allowed.join(", ")
                ),
            ));
        }
    }
    let name = e.name.clone();
    let gap = non_negative(key, "gap", e.gap)?;
    if gap > 0.0 && !top {
        return Err(bad(
            key,
            "`gap` is allowed only for elements of the body's parallel law",
        ));
    }
    let law = match e.kind.as_str() {
        "linear" => {
            let k = positive(key, "k", e.k)?;
            let p = match (e.preload, e.free_length, e.installed_length) {
                (Some(_), Some(_), _) | (Some(_), _, Some(_)) => {
                    return Err(bad(
                        key,
                        "give `preload` or `free_length` + `installed_length`, not both",
                    ));
                }
                (Some(p), None, None) => non_negative(key, "preload", Some(p))?,
                (None, Some(lf), Some(li)) => {
                    if li > lf {
                        return Err(bad(
                            key,
                            format!("installed_length {li} is longer than free_length {lf}"),
                        ));
                    }
                    k * (lf - li)
                }
                (None, None, None) => 0.0,
                _ => {
                    return Err(bad(key, "`free_length` and `installed_length` go together"));
                }
            };
            Elastic::Linear { k, p }
        }
        "progressive" => {
            let rates = e.rates.clone().unwrap_or_default();
            let knees = e.knees.clone().unwrap_or_default();
            if rates.is_empty() || rates.len() != knees.len() + 1 {
                return Err(bad(key, "needs `rates` with one entry more than `knees`"));
            }
            if rates.iter().any(|r| !(r.is_finite() && *r > 0.0)) {
                return Err(bad(key, "every rate must be positive"));
            }
            if knees.windows(2).any(|w| w[1] <= w[0]) || knees.first().is_some_and(|k| *k <= 0.0) {
                return Err(bad(key, "`knees` must be positive and increasing"));
            }
            Elastic::Progressive {
                p: non_negative(key, "preload", e.preload)?,
                rates,
                knees,
            }
        }
        "conical" => {
            let d = positive(key, "wire", e.wire)?;
            let [a, b] = e.diameters.ok_or_else(|| bad(key, "needs `diameters`"))?;
            if !(a > d && b > d && a.is_finite() && b.is_finite()) {
                return Err(bad(
                    key,
                    "`diameters` are mean coil diameters, larger than the wire",
                ));
            }
            let n = positive(key, "coils", e.coils)?;
            let g_mod = positive(key, "shear_modulus", e.shear_modulus)?;
            let g = match (e.pitch_gap, e.free_length, e.solid_length) {
                (Some(g), None, None) => positive(key, "pitch_gap", Some(g))?,
                (None, Some(lf), Some(ls)) => {
                    if lf <= ls {
                        return Err(bad(key, "free_length must exceed solid_length"));
                    }
                    (lf - ls) / n
                }
                _ => {
                    return Err(bad(
                        key,
                        "give `pitch_gap` or `free_length` + `solid_length`",
                    ));
                }
            };
            let c = 64.0 / (g_mod * d.powi(4));
            let s0 = non_negative(key, "installed", e.installed)?;
            if s0 >= n * g {
                return Err(bad(key, "`installed` deflection reaches the block"));
            }
            Elastic::Conical(Conical {
                r1: 0.5 * a.min(b),
                r2: 0.5 * a.max(b),
                n,
                g,
                c,
                s0,
            })
        }
        "table" => {
            let s = e
                .deflection
                .clone()
                .ok_or_else(|| bad(key, "needs `deflection`"))?;
            let f = match &e.force {
                Some(ForceKey::List(f)) => f.clone(),
                _ => return Err(bad(key, "needs `force` as a list of numbers")),
            };
            if s.len() < 2 || s.len() != f.len() {
                return Err(bad(
                    key,
                    "`deflection` and `force` need the same length, at least 2",
                ));
            }
            if s.windows(2).any(|w| w[1] <= w[0]) || s.iter().chain(&f).any(|v| !v.is_finite()) {
                return Err(bad(key, "`deflection` must increase, all values finite"));
            }
            if f.windows(2).any(|w| w[1] < w[0]) {
                return Err(bad(
                    key,
                    "`force` must not decrease (a spring that softens to negative stiffness has no unique state); use an expression for such a law",
                ));
            }
            let cubic = match e.interpolation.as_deref() {
                None | Some("linear") => false,
                Some("monotone-cubic") => true,
                Some(o) => {
                    return Err(bad(
                        key,
                        format!("interpolation `{o}`: linear or monotone-cubic"),
                    ));
                }
            };
            Elastic::Table(Table::new(s, f, cubic))
        }
        "expression" => {
            let src = match &e.force {
                Some(ForceKey::Text(s)) => s.clone(),
                Some(ForceKey::Number(v)) => format!("{v:?}"),
                _ => return Err(bad(key, "needs `force` as an expression of x, v, t")),
            };
            return Ok(Node::Expression {
                name,
                f: compile(&format!("{key}.force"), &src)?,
            });
        }
        "damper" => {
            return Ok(Node::Damper {
                name,
                c: non_negative(key, "damping", e.damping.or(Some(f64::NAN)))
                    .map_err(|_| bad(key, "needs `damping` >= 0"))?,
            });
        }
        "friction" => {
            let f = match e.force {
                Some(ForceKey::Number(f)) if f.is_finite() && f >= 0.0 => f,
                _ => return Err(bad(key, "needs `force` >= 0 (N)")),
            };
            return Ok(Node::Friction { name, f });
        }
        _ => unreachable!("type checked above"),
    };
    let block = match (e.block, law.own_block(), e.kind.as_str()) {
        (Some(b), _, _) => Some(positive(key, "block", Some(b))?),
        (None, Some(b), _) => Some(b),
        (None, None, "linear") => match (e.installed_length, e.solid_length) {
            (Some(li), Some(ls)) if li > ls => Some(li - ls),
            (_, Some(_)) => {
                return Err(bad(
                    key,
                    "`solid_length` needs an `installed_length` longer than it",
                ));
            }
            _ => None,
        },
        _ => None,
    };
    let mass = non_negative(key, "mass", e.mass)?;
    let share = match e.mass_share {
        Some(v) if v.is_finite() && (0.0..=1.0).contains(&v) => {
            if e.mass.is_none() {
                return Err(bad(key, "`mass_share` needs `mass`"));
            }
            v
        }
        Some(v) => return Err(bad(key, format!("`mass_share` = {v} must lie in [0, 1]"))),
        None => match &law {
            Elastic::Conical(c) => c.mass_share(),
            _ => RAYLEIGH_SHARE,
        },
    };
    if mass > 0.0 && gap > 0.0 {
        return Err(bad(
            key,
            "a spring with a `gap` does not move with the body until it touches; its `mass` \
             cannot count (leave `mass` out, or give the moving part's mass in the body's `mass`)",
        ));
    }
    if mass > 0.0 && !top {
        return Err(bad(
            key,
            "`mass` of an element of a series stack is not supported: the members move by \
             different amounts (give the stack's effective mass in the body's `mass`)",
        ));
    }
    Ok(Node::Elastic {
        name,
        law,
        gap,
        block,
        mass,
        share,
    })
}

/// The share of a spring's mass that moves with its end when the coils
/// deflect evenly along it (Rayleigh: the speed of a coil grows linearly
/// from the fixed end, so the kinetic energy is that of a third of the
/// mass at the end speed).
pub const RAYLEIGH_SHARE: f64 = 1.0 / 3.0;
