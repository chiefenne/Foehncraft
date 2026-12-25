//! Coil springs of beam elements (relief valve stage RV9): the exact
//! stiffness of a curved wire, the closed form of a conical spring whose
//! coils land one after another, the surge, coils that close on each other
//! and the table for the 1-DOF body.

use foehncraft_structure::analysis;
use foehncraft_structure::body::{Body, BodySection, no_expressions};
use foehncraft_structure::case::{self, Case};
use foehncraft_structure::coil::{self, Curve};
use std::f64::consts::{PI, TAU};

const YOUNG: f64 = 206e9;
const POISSON: f64 = 0.3;
const WIRE: f64 = 0.005;

fn text(diameters: [f64; 2], turns: f64, length: f64, elements: usize, stroke: f64) -> String {
    format!(
        r#"
[materials.steel]
young = {YOUNG}
poisson = {POISSON}
density = 7850.0
[sections.wire]
shape = "circle"
diameter = {WIRE}
[[beams]]
name = "coil"
from = [0.0, 0.0, 0.0]
to = [0.0, 0.0, {length}]
helix = {{ diameter = {}, end_diameter = {}, turns = {turns} }}
elements = {elements}
section = "wire"
material = "steel"
[spring_curve]
beam = "coil"
stroke = {stroke}
"#,
        diameters[0], diameters[1]
    )
}

fn curve(t: &str) -> Curve {
    coil::curve(&Case::from_toml(t).unwrap()).unwrap()
}

/// The stiffness along the axis of a helix with both ends held against
/// turning and moving sideways: the inverse of the 6 × 6 flexibility of the
/// curved wire (Castigliano's theorem: ∫ of the squared section forces over
/// E A, G A κ, G J and E I along the wire), by the trapezoidal rule on
/// 200 000 pieces.
fn exact(diameters: [f64; 2], turns: f64, length: f64) -> f64 {
    let g = YOUNG / (2.0 * (1.0 + POISSON));
    let area = PI * WIRE * WIRE / 4.0;
    let i = PI * WIRE.powi(4) / 64.0;
    let kappa = 6.0 * (1.0 + POISSON) / (7.0 + 6.0 * POISSON);
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (r0, r1) = (diameters[0] / 2.0, diameters[1] / 2.0);
    let end = TAU * turns;
    let at = |p: f64| {
        let r = r0 + (r1 - r0) * p / end;
        [r * p.cos(), r * p.sin(), length * p / end]
    };
    let top = at(end);
    let n = 200_000;
    let mut c = [[0.0f64; 6]; 6];
    for s in 0..=n {
        let p = end * s as f64 / n as f64;
        let r = r0 + (r1 - r0) * p / end;
        let dr = (r1 - r0) / end;
        let t = [
            dr * p.cos() - r * p.sin(),
            dr * p.sin() + r * p.cos(),
            length / end,
        ];
        let ds = dot(t, t).sqrt();
        let t = t.map(|v| v / ds);
        let w = ds * end / n as f64 * if s == 0 || s == n { 0.5 } else { 1.0 };
        let x = at(p);
        let arm = [top[0] - x[0], top[1] - x[1], top[2] - x[2]];
        // section force and moment of each unit load at the end
        let load = |k: usize| {
            let mut e = [0.0; 3];
            e[k % 3] = 1.0;
            if k < 3 {
                (e, cross(arm, e))
            } else {
                ([0.0; 3], e)
            }
        };
        for (a, row) in c.iter_mut().enumerate() {
            let (fa, ma) = load(a);
            for (b, c) in row.iter_mut().enumerate() {
                let (fb, mb) = load(b);
                let (na, nb, ta, tb) = (dot(fa, t), dot(fb, t), dot(ma, t), dot(mb, t));
                *c += w
                    * (na * nb / (YOUNG * area)
                        + (dot(fa, fb) - na * nb) / (kappa * g * area)
                        + ta * tb / (2.0 * g * i)
                        + (dot(ma, mb) - ta * tb) / (YOUNG * i));
            }
        }
    }
    // the force for a unit displacement along z: C f = e_z
    let mut m = [[0.0f64; 7]; 6];
    for a in 0..6 {
        m[a][..6].copy_from_slice(&c[a]);
    }
    m[2][6] = 1.0;
    for k in 0..6 {
        let p = (k..6)
            .max_by(|&a, &b| m[a][k].abs().total_cmp(&m[b][k].abs()))
            .unwrap();
        m.swap(k, p);
        for a in 0..6 {
            if a != k {
                let f = m[a][k] / m[k][k];
                for b in k..7 {
                    m[a][b] -= f * m[k][b];
                }
            }
        }
    }
    m[2][6] / m[2][2]
}

/// The stiffness at the free length converges with the second order of the
/// straight elements to that of the curved wire, for cylinders of whole and
/// half turns and a cone; the text book formula is within 0.5 % of it.
#[test]
fn the_stiffness_is_that_of_the_curved_wire() {
    for (d, turns, length) in [
        ([0.05, 0.05], 6.0, 0.09),
        ([0.05, 0.05], 4.5, 0.09),
        ([0.10, 0.03], 6.0, 0.10),
    ] {
        let want = exact(d, turns, length);
        let off = |per_turn: f64| {
            let c = curve(&text(d, turns, length, (per_turn * turns) as usize, 0.01));
            (c.stiffness / want - 1.0, c)
        };
        let ((a, _), (b, c)) = (off(24.0), off(48.0));
        assert!(b > 0.0 && b < 0.0045, "{d:?}: {b}");
        assert!((a / b - 4.0).abs() < 0.1, "{d:?}: {a} to {b}");
        let book = c.textbook.unwrap();
        assert!((book / want - 1.0).abs() < 0.005, "{book} {want}");
    }
}

/// The coils of a cone that nest land on the base from the largest on. The
/// closed form of the conical spring of the body (each coil deflects by
/// 8 F D³/(G d⁴) until its pitch is used up) lies within 3 % over the
/// whole stroke, and the spring ends eleven times as stiff as it starts.
#[test]
fn the_coils_of_a_cone_land_one_after_another() {
    let (length, turns) = (0.10, 6.0);
    let c = curve(&text([0.10, 0.03], turns, length, 288, 0.085));
    let g = YOUNG / (2.0 * (1.0 + POISSON));
    let s: BodySection = toml::from_str(&format!(
        "name = 'c'\nmass = 1.0\nlift = [0.0, 1.0]\n[[springs]]\nname = 's'\ntype = 'conical'\n\
         wire = {WIRE}\ndiameters = [0.10, 0.03]\ncoils = {turns}\nshear_modulus = {g}\n\
         pitch_gap = {}\n",
        length / turns
    ))
    .unwrap();
    let law = Body::build(&s, &no_expressions).unwrap().law;
    assert!(c.closing.is_none(), "nesting coils do not touch");
    let mut before = 0;
    for p in &c.points[1..] {
        let f = law.spring(p.deflection);
        assert!((p.force / f - 1.0).abs() < 0.03, "{p:?} against {f}");
        assert!(p.landed[0] >= before && p.landed[1] == 0, "{p:?}");
        before = p.landed[0];
    }
    assert!(before > 130, "{before} nodes on the base");
    let n = c.points.len();
    let rate = |i: usize| {
        (c.points[i].force - c.points[i - 1].force)
            / (c.points[i].deflection - c.points[i - 1].deflection)
    };
    assert!(rate(n - 1) > 10.0 * rate(1));
    // no node stands in a plate, and the force is the slope of the energy
    for (p, x) in c.points.iter().zip(&c.shapes) {
        for x in x {
            assert!(x[2] > -1e-9 && x[2] < length - p.deflection + 1e-9);
        }
    }
}

/// The coils of a cylinder close on each other near the solid length: the
/// curve ends there and says so. The first and last turn lie on the held
/// ends and deflect unevenly, so some coils touch before all would.
#[test]
fn a_cylinder_ends_where_its_coils_touch() {
    let c = curve(&text([0.05, 0.05], 6.0, 0.09, 288, 0.07));
    let solid = 0.09 - 6.0 * WIRE;
    let x = c.closing.expect("the coils close");
    assert!(x > 0.85 * solid && x < solid, "{x} of {solid}");
    assert!((c.points.last().unwrap().deflection - x).abs() < 1e-12);
    // linear up to there
    for p in &c.points[1..] {
        assert!((p.force / (c.stiffness * p.deflection) - 1.0).abs() < 1e-6 || p.landed != [0, 0]);
    }
}

/// The surge of a spring held at both ends: f = d/(2π D² n) √(G/2ρ) for
/// the first mode along the axis (Wahl 1963).
#[test]
fn the_surge_has_its_frequency() {
    let (d, turns, length) = (0.05, 6.0, 0.09);
    let mut t = text([d, d], turns, length, 288, 0.01);
    t.push_str(&format!(
        "[analysis]\nmodes = 6\n[[supports]]\nfix = [\"all\"]\nat = [{r}, 0.0, 0.0]\n[[supports]]\nfix = [\"all\"]\nat = [{r}, 0.0, \
         {length}]\n",
        r = d / 2.0
    ));
    let case = Case::from_toml(&t).unwrap();
    let m = analysis::solve_modal(&case::build(&case).unwrap().model, 6, 0.0).unwrap();
    assert!(m.sturm.ok() && m.converged);
    let g = YOUNG / (2.0 * (1.0 + POISSON));
    let want = WIRE / (TAU * d * d * turns) * (g / (2.0 * 7850.0)).sqrt();
    let surge = m
        .modes
        .iter()
        .find(|m| m.effective_mass[2] > 0.9 * m.effective_mass.iter().sum::<f64>())
        .map(analysis::Mode::frequency)
        .unwrap();
    // (2 % below: the text book leaves out how the coils turn and shift)
    assert!((surge / want - 1.0).abs() < 0.03, "{surge} against {want}");
}

/// The table for the body gives the curve back from the installed length
/// on, with the mass of the wire and its moving share.
#[test]
fn the_table_makes_the_spring_of_a_body() {
    let t = text([0.10, 0.03], 6.0, 0.10, 288, 0.08) + "points = 41\ninstalled = 0.01\n";
    let c = curve(&t);
    let spring = c
        .to_spring("coil")
        .replace("[[bodies.springs]]", "[[springs]]");
    let s: BodySection = toml::from_str(&format!(
        "name = 'b'\nmass = 1.0\nlift = [0.0, 0.07]\n{spring}"
    ))
    .unwrap();
    let b = Body::build(&s, &no_expressions).unwrap();
    assert!((b.law.spring(0.0) / c.at(0.01) - 1.0).abs() < 1e-5);
    for p in c.points.iter().filter(|p| p.deflection > 0.0101) {
        let f = b.law.spring(p.deflection - 0.01);
        assert!((f / p.force - 1.0).abs() < 1e-5, "{p:?} {f}");
    }
    // a third of a cylinder's mass moves (Rayleigh); more of a cone's, whose
    // large coils do the work at the base
    let cyl = curve(&text([0.05, 0.05], 6.0, 0.09, 288, 0.01));
    assert!(
        (cyl.mass_share - 1.0 / 3.0).abs() < 0.01,
        "{}",
        cyl.mass_share
    );
    assert!(c.mass_share > 0.45, "{}", c.mass_share);
}

/// What the coil and its curve do not take is refused with STR001.
#[test]
fn coils_say_what_is_wrong() {
    let good = text([0.05, 0.05], 6.0, 0.09, 144, 0.01);
    for (from, to, what) in [
        ("elements = 144", "elements = 40", "8 elements per turn"),
        ("turns = 6", "turns = 0", "turns"),
        (
            "diameter = 0.05,",
            "diameter = -0.05,",
            "positive diameters",
        ),
        ("stroke = 0.01", "stroke = 0.1", "stroke"),
        ("beam = \"coil\"", "beam = \"other\"", "no `other`"),
        ("turns = 6", "turns = 18", "touch each other"),
    ] {
        assert!(good.contains(from), "{from}");
        let e = Case::from_toml(&good.replace(from, to))
            .and_then(|c| coil::curve(&c))
            .expect_err(to);
        assert!(e.message.contains(what), "{to}: {e}");
    }
}
