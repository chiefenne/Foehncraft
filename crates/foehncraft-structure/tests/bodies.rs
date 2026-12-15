//! The 1-DOF body and its spring library (RV1) against analytic solutions:
//! spring-mass oscillation, damped oscillation, pop-off at the preload
//! under a pressure ramp, impact with restitution, Coulomb friction, the
//! conical spring, series and parallel laws, the latch, the block length
//! and a bitwise restart.

use foehncraft_structure::body::run::{self, Case};
use foehncraft_structure::body::spring::ForceFn;
use foehncraft_structure::body::{Body, BodySection, Mode, no_expressions, no_flow};
use foehncraft_structure::{Error, codes};
use std::sync::Arc;

fn body(toml_text: &str) -> Body {
    let s: BodySection = toml::from_str(toml_text).expect("body section");
    Body::build(&s, &no_expressions).expect("body")
}

fn body_err(toml_text: &str) -> Error {
    let s: BodySection = toml::from_str(toml_text).expect("body section");
    Body::build(&s, &test_compiler).expect_err("must fail")
}

/// A stand-in for the solver's expression compiler: a few fixed laws.
fn test_compiler(_key: &str, src: &str) -> Result<ForceFn, Error> {
    let f: ForceFn = match src {
        "1e4*x" => Arc::new(|x, _, _| 1e4 * x),
        "pulse" => Arc::new(|_, _, t| if t < 0.01 { 3000.0 } else { 0.0 }),
        _ => return Err(Error::new(codes::BODY, format!("unknown {src}"))),
    };
    Ok(f)
}

fn advance_to(b: &mut Body, t: f64, dt: f64) -> Vec<foehncraft_structure::body::Event> {
    let mut ev = Vec::new();
    let mut n = 0u64;
    while b.state.time < t - 1e-15 {
        n += 1;
        let target = n as f64 * dt;
        let step = target - b.state.time;
        b.advance(step, &no_flow, &mut ev);
        b.state.time = target;
    }
    ev
}

#[test]
fn free_spring_mass_oscillates_as_cosine() {
    // equilibrium at 0.5 by a constant load; released at 0.3
    let (m, k) = (2.0f64, 1.0e4f64);
    let mut b = body(
        r#"
name = "m"
mass = 2.0
lift = [0.0, 1.0]
start = { lift = 0.3 }
load = { force = 5000.0 }
[[springs]]
name = "s"
type = "linear"
k = 1.0e4
"#,
    );
    let w = (k / m).sqrt();
    let period = 2.0 * std::f64::consts::PI / w;
    let dt = period / 400.0; // RK4: about 1e-9 of the amplitude per period
    let mut worst: f64 = 0.0;
    let mut n = 0u64;
    while b.state.time < 2.0 * period {
        n += 1;
        let target = n as f64 * dt;
        let step = target - b.state.time;
        b.advance(step, &no_flow, &mut Vec::new());
        b.state.time = target;
        let exact = 0.5 - 0.2 * (w * target).cos();
        worst = worst.max((b.state.lift - exact).abs());
    }
    assert!(worst < 1e-8, "lift error {worst:e}");
    let defect = b.state.ledger.defect(b.kinetic()).abs();
    assert!(defect < 1e-8 * 5000.0 * 0.4, "ledger defect {defect:e}");
    assert_eq!(b.state.impacts, 0);
}

#[test]
fn damped_oscillation_matches_the_exact_decay() {
    let (m, k, zeta) = (1.0f64, 4.0e4f64, 0.1f64);
    let c = 2.0 * zeta * (k * m).sqrt();
    let mut b = body(&format!(
        r#"
name = "m"
mass = 1.0
lift = [0.0, 1.0]
start = {{ lift = 0.6 }}
load = {{ force = 20000.0 }}
[[springs]]
name = "s"
type = "linear"
k = 4.0e4
[[springs]]
name = "d"
type = "damper"
damping = {c:?}
"#
    ));
    let w = (k / m).sqrt();
    let wd = w * (1.0 - zeta * zeta).sqrt();
    let dt = 1e-4;
    let mut worst: f64 = 0.0;
    let mut n = 0u64;
    while b.state.time < 0.1 {
        n += 1;
        let t = n as f64 * dt;
        let step = t - b.state.time;
        b.advance(step, &no_flow, &mut Vec::new());
        b.state.time = t;
        let exact = 0.5
            + 0.1
                * (-zeta * w * t).exp()
                * ((wd * t).cos() + zeta / (1.0 - zeta * zeta).sqrt() * (wd * t).sin());
        worst = worst.max((b.state.lift - exact).abs());
    }
    assert!(worst < 1e-9, "lift error {worst:e}");
    let l = b.state.ledger;
    assert!(l.damper < 0.0);
    assert!(b.state.ledger.defect(b.kinetic()).abs() < 1e-7, "{l:?}");
}

#[test]
fn pops_off_when_the_pressure_force_passes_the_preload() {
    // F = r A t, preload P: lift-off at t0 = P/(r A), then
    // x(tau) = (r A / k)(tau - sin(w tau)/w)
    let (m, k, p, a, r) = (2.0f64, 1.0e5f64, 500.0f64, 0.01f64, 2.0e6f64);
    let sec: BodySection = toml::from_str(
        r#"
name = "plate"
mass = 2.0
lift = [0.0, 0.05]
load = { pressure = "ramp", area = 0.01 }
[[springs]]
name = "main"
type = "linear"
k = 1.0e5
preload = 500.0
"#,
    )
    .expect("section");
    let ramp = |_: &str, _: &str| -> Result<ForceFn, Error> { Ok(Arc::new(|_, _, t| 2.0e6 * t)) };
    let mut b = Body::build(&sec, &ramp).expect("body");
    let ev = advance_to(&mut b, 0.05, 1e-4);
    let t0 = p / (r * a);
    let off = ev.iter().find(|e| e.kind == "lift-off").expect("lift-off");
    assert!(
        (off.time - t0).abs() < 1e-12,
        "lift-off {} vs {t0}",
        off.time
    );
    let w = (k / m).sqrt();
    let tau = 0.05 - t0;
    let exact = r * a / k * (tau - (w * tau).sin() / w);
    let err = (b.state.lift - exact).abs();
    // RK4 at the default sub-step (about 280 per period): 1e-8
    assert!(err < 1e-8 * exact, "lift {} vs {exact}", b.state.lift);
    assert_eq!(b.state.mode, Mode::Free);
    // with guide friction the plate lifts off when the force passes the
    // preload plus the friction: (500 + 100) / (2e6 * 0.01) = 0.03 s
    let mut sec = sec.clone();
    sec.springs
        .push(toml::from_str("name = \"guide\"\ntype = \"friction\"\nforce = 100.0").unwrap());
    let mut b = Body::build(&sec, &ramp).expect("body");
    let ev = advance_to(&mut b, 0.05, 1e-4);
    let off = ev.iter().find(|e| e.kind == "lift-off").expect("lift-off");
    assert!((off.time - 0.03).abs() < 1e-12, "lift-off {}", off.time);
}

#[test]
fn impact_rebounds_with_the_restitution() {
    // dropped from 0.05 m onto the seat under gravity, e = 0.5
    let mut b = body(
        r#"
name = "ball"
mass = 1.0
lift = [0.0, 1.0]
restitution = 0.5
gravity = [0.0, -9.81, 0.0]
start = { lift = 0.05 }
"#,
    );
    let ev = advance_to(&mut b, 0.2, 1e-3);
    let hit = ev.iter().find(|e| e.kind == "seat-impact").expect("impact");
    let v0 = (2.0 * 9.81 * 0.05f64).sqrt();
    assert!(
        (hit.velocity + v0).abs() < 1e-9,
        "{} vs {}",
        hit.velocity,
        -v0
    );
    assert!((hit.time - (2.0 * 0.05 / 9.81f64).sqrt()).abs() < 1e-10);
    // the second impact comes at 0.202 s; the apex after it is e^4 h
    let mut apex: f64 = 0.0;
    let mut n = 200u64;
    while b.state.time < 0.3 {
        n += 1;
        let t = n as f64 * 1e-3;
        let step = t - b.state.time;
        b.advance(step, &no_flow, &mut Vec::new());
        b.state.time = t;
        apex = apex.max(b.state.lift);
    }
    assert!((apex - 0.0625 * 0.05).abs() < 1e-6, "apex {apex}");
    let l = b.state.ledger;
    let lost = 0.5 * v0 * v0 * (1.0 - 0.25);
    assert!(l.impact >= lost * (1.0 - 1e-9), "{l:?}");
    assert!(b.state.ledger.defect(b.kinetic()).abs() < 1e-9);
}

#[test]
fn comes_to_rest_on_the_seat_after_bouncing() {
    let mut b = body(
        r#"
name = "ball"
mass = 1.0
lift = [0.0, 1.0]
restitution = 0.3
gravity = [0.0, -9.81, 0.0]
start = { lift = 0.02 }
"#,
    );
    advance_to(&mut b, 1.0, 1e-3);
    assert_eq!(b.state.mode, Mode::Seated);
    assert_eq!(b.state.lift, 0.0);
    assert!(b.state.ledger.defect(b.kinetic()).abs() < 1e-9);
}

#[test]
fn coulomb_friction_loses_two_friction_strokes_per_half_cycle_and_sticks() {
    // k = 1e4, Fc = 50: each half cycle the amplitude drops by 2 Fc/k = 1 cm
    let mut b = body(
        r#"
name = "slider"
mass = 1.0
lift = [0.0, 1.0]
start = { lift = 0.535 }
load = { force = 5000.0 }
[[springs]]
name = "s"
type = "linear"
k = 1.0e4
[[springs]]
name = "f"
type = "friction"
force = 50.0
"#,
    );
    let ev = advance_to(&mut b, 0.5, 1e-4);
    // turning points: 0.535 -> 0.475 -> 0.515 -> 0.495, stuck there
    // (|k (x - 0.5)| = 50 <= Fc)
    let stick = ev.iter().find(|e| e.kind == "stick").expect("stick");
    assert!((stick.lift - 0.495).abs() < 1e-9, "stick at {}", stick.lift);
    assert_eq!(b.state.mode, Mode::Stuck);
    let w = (1.0e4f64).sqrt();
    let t_stick = 3.0 * std::f64::consts::PI / w;
    assert!(
        (stick.time - t_stick).abs() < 1e-9,
        "{} vs {t_stick}",
        stick.time
    );
    assert!(b.state.ledger.defect(b.kinetic()).abs() < 1e-8);
}

#[test]
fn cylindrical_and_conical_springs_follow_the_closed_forms() {
    let (g, d, n, gap) = (79.3e9f64, 0.004f64, 6.0f64, 0.003f64);
    // cylindrical: k = G d^4 / (8 D^3 n) until every coil is solid at n g
    let b = body(
        r#"
name = "c"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "cyl"
type = "conical"
wire = 0.004
diameters = [0.04, 0.04]
coils = 6
shear_modulus = 79.3e9
pitch_gap = 0.003
"#,
    );
    let k = g * d.powi(4) / (8.0 * 0.04f64.powi(3) * n);
    let s = 0.01;
    assert!((b.law.spring(s) / (k * s) - 1.0).abs() < 1e-12);
    assert!((b.stop - n * gap).abs() < 1e-15, "block {}", b.stop);
    // conical: before any coil is solid, d = 16 F n (R1+R2)(R1^2+R2^2)/(G d^4)
    let b = body(
        r#"
name = "c"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "cone"
type = "conical"
wire = 0.004
diameters = [0.03, 0.06]
coils = 6
shear_modulus = 79.3e9
pitch_gap = 0.003
"#,
    );
    let (r1, r2) = (0.015f64, 0.03f64);
    let c = 64.0 / (g * d.powi(4));
    let f_first = gap / (c * r2.powi(3)); // the large coil closes
    let f = 0.5 * f_first;
    // n c F (R2^4 - R1^4) / (4 (R2 - R1)) = 16 F n (R1+R2)(R1^2+R2^2)/(G d^4)
    let delta2 = n * c * f * (r2.powi(4) - r1.powi(4)) / (4.0 * (r2 - r1));
    let closed = 16.0 * f * n * (r1 + r2) * (r1 * r1 + r2 * r2) / (g * d.powi(4));
    assert!((delta2 / closed - 1.0).abs() < 1e-12);
    assert!((b.law.spring(delta2) / f - 1.0).abs() < 1e-10);
    // progressive: stiffer once coils close; solid at n g with all closed
    let k_soft = (b.law.spring(1e-4) - b.law.spring(0.0)) / 1e-4;
    let s_late = 0.9 * n * gap;
    let k_late = (b.law.spring(s_late + 1e-6) - b.law.spring(s_late - 1e-6)) / 2e-6;
    assert!(k_late > 2.0 * k_soft, "{k_late} vs {k_soft}");
    assert!((b.stop - n * gap).abs() < 1e-15);
    let f_full = gap / (c * r1.powi(3));
    assert!((b.law.spring(b.stop) / f_full - 1.0).abs() < 1e-9);
}

#[test]
fn series_and_parallel_laws_combine_stiffnesses() {
    let b = body(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "a"
type = "linear"
k = 1.0e4
[[springs]]
name = "b"
type = "linear"
k = 3.0e4
[[springs]]
name = "c"
type = "linear"
k = 2.0e3
gap = 0.1
[spring_law]
parallel = [{ series = ["a", "b"] }, "c"]
"#,
    );
    // series 1/(1/1e4 + 1/3e4) = 7500 N/m; c touches after 0.1 m
    assert!((b.law.spring(0.05) / (7500.0 * 0.05) - 1.0).abs() < 1e-12);
    let f = b.law.spring(0.3);
    assert!(
        (f / (7500.0 * 0.3 + 2.0e3 * 0.2) - 1.0).abs() < 1e-12,
        "{f}"
    );
}

#[test]
fn table_progressive_and_expression_springs_agree_with_their_laws() {
    let b = body(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "p"
type = "progressive"
preload = 100.0
rates = [1.0e3, 4.0e3]
knees = [0.2]
"#,
    );
    assert!((b.law.spring(0.1) - 200.0).abs() < 1e-9);
    assert!((b.law.spring(0.3) - (100.0 + 200.0 + 400.0)).abs() < 1e-9);
    let t = body(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "t"
type = "table"
deflection = [0.0, 0.2, 0.5, 1.0]
force = [100.0, 300.0, 1500.0, 3500.0]
"#,
    );
    for s in [0.0, 0.1, 0.2, 0.3, 0.5] {
        assert!((t.law.spring(s) - b.law.spring(s)).abs() < 1e-9, "at {s}");
    }
    let mc = body(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "t"
type = "table"
deflection = [0.0, 0.2, 0.5, 1.0]
force = [100.0, 300.0, 1500.0, 3500.0]
interpolation = "monotone-cubic"
"#,
    );
    let pts = [(0.0, 100.0), (0.2, 300.0), (0.5, 1500.0), (1.0, 3500.0)];
    for (s, f) in pts {
        assert!((mc.law.spring(s) - f).abs() < 1e-9);
    }
    let mut last = mc.law.spring(0.0);
    for i in 1..=200 {
        let v = mc.law.spring(i as f64 / 200.0);
        assert!(v >= last, "not monotone at {i}");
        last = v;
    }
    let s: BodySection = toml::from_str(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "e"
type = "expression"
force = "1e4*x"
"#,
    )
    .expect("section");
    let e = Body::build(&s, &test_compiler).expect("body");
    let f = e.law.forces(0.25, 0.0, 0.0);
    assert!((f.expression - 2500.0).abs() < 1e-12);
}

#[test]
fn the_block_length_of_a_linear_spring_is_a_hard_stop() {
    let b = body(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 0.1]
[[springs]]
name = "s"
type = "linear"
k = 1.0e4
free_length = 0.08
installed_length = 0.06
solid_length = 0.03
"#,
    );
    assert!((b.stop - 0.03).abs() < 1e-15);
    assert!(
        (b.law.spring(0.0) - 200.0).abs() < 1e-12,
        "preload k (lf - li)"
    );
}

#[test]
fn the_latch_keeps_the_body_open() {
    let s: BodySection = toml::from_str(
        r#"
name = "flap"
mass = 1.0
lift = [0.0, 0.05]
latch_lift = 0.02
load = { force = "pulse" }
[[springs]]
name = "s"
type = "linear"
k = 2.0e4
preload = 200.0
"#,
    )
    .expect("section");
    let mut b = Body::build(&s, &test_compiler).expect("body");
    let ev = advance_to(&mut b, 0.2, 1e-4);
    assert!(ev.iter().any(|e| e.kind == "latched"));
    assert!(ev.iter().any(|e| e.kind == "latch-impact"));
    assert!(b.state.lift >= 0.02 - 1e-15, "lift {}", b.state.lift);
    assert_eq!(b.state.mode, Mode::Seated);
    assert!(b.state.latched);
}

#[test]
fn a_hinged_flap_feels_the_gravity_moment() {
    // centre of mass 0.1 m from the hinge along x, gravity -y, axis z:
    // moment (r x m g) . z = -m g r at the seat
    let b = body(
        r#"
name = "flap"
motion = "rotation"
axis = [0.0, 0.0, 1.0]
hinge = [0.0, 0.0, 0.0]
center_of_mass = [0.1, 0.0, 0.0]
mass = 2.0
inertia = 0.02
lift = [0.0, 1.2]
gravity = [0.0, -9.81, 0.0]
"#,
    );
    let f = b.forces(&no_flow);
    assert!(
        (f.gravity + 2.0 * 9.81 * 0.1).abs() < 1e-12,
        "{}",
        f.gravity
    );
}

#[test]
fn a_restart_continues_bit_for_bit() {
    let text = |end: f64| {
        format!(
            r#"
[run]
end_time = {end:?}
step = 1e-4
[[bodies]]
name = "plate"
mass = 1.0
lift = [0.0, 0.02]
restitution = 0.4
start = {{ lift = 0.015, velocity = -0.3 }}
[[bodies.springs]]
name = "s"
type = "linear"
k = 5.0e4
preload = 50.0
[[bodies.springs]]
name = "f"
type = "friction"
force = 5.0
[[bodies.springs]]
name = "d"
type = "damper"
damping = 2.0
"#
        )
    };
    let full = run::run(
        &Case::from_toml(&text(0.04)).unwrap(),
        &no_expressions,
        None,
    )
    .unwrap();
    let half = run::run(
        &Case::from_toml(&text(0.02)).unwrap(),
        &no_expressions,
        None,
    )
    .unwrap();
    let json = serde_json::to_string(&half.restart()).unwrap();
    let r: run::Restart = serde_json::from_str(&json).unwrap();
    let rest = run::run(
        &Case::from_toml(&text(0.04)).unwrap(),
        &no_expressions,
        Some(&r),
    )
    .unwrap();
    let (a, b) = (&full.bodies[0].state, &rest.bodies[0].state);
    assert_eq!(a.lift.to_bits(), b.lift.to_bits());
    assert_eq!(a.velocity.to_bits(), b.velocity.to_bits());
    assert_eq!(a.impacts, b.impacts);
    assert_eq!(a, b);
    assert!(a.impacts > 0);
    assert_eq!(full.steps, rest.steps);
}

#[test]
fn broken_spring_laws_are_refused_with_a_code() {
    let e = body_err(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "s"
type = "linear"
k = 1.0
[[springs]]
name = "d"
type = "damper"
damping = 1.0
[spring_law]
series = ["s", "d"]
"#,
    );
    assert_eq!(e.code, codes::BODY);
    assert!(e.message.contains("series"), "{}", e.message);
    let e = body_err(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "s"
type = "linear"
k = 1.0
wire = 0.1
"#,
    );
    assert!(e.message.contains("`wire` is not a key"), "{}", e.message);
    let e = body_err(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "s"
type = "linear"
k = 1.0
[spring_law]
parallel = ["s", "t"]
"#,
    );
    assert!(e.message.contains("no element `t`"), "{}", e.message);
    let e = body_err(
        r#"
name = "b"
mass = 1.0
lift = [0.0, 1.0]
[[springs]]
name = "t"
type = "table"
deflection = [0.0, 1.0]
force = [10.0, 5.0]
"#,
    );
    assert!(e.message.contains("must not decrease"), "{}", e.message);
}

#[test]
fn the_work_ledger_closes_through_impacts_springs_and_friction() {
    // the gallery's pulse on the relief plate: pop-off, the conical spring
    // touches, the plate strikes the stop, falls back and reseats
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../examples/cases/body/relief_plate_pulse.toml"
    ))
    .expect("case");
    let case = Case::from_toml(&text).expect("case");
    let pulse = |_: &str, _: &str| -> Result<ForceFn, Error> {
        Ok(Arc::new(|_, _, t: f64| {
            6.0e5 * (t / 0.03) * (1.0 - t / 0.03).exp()
        }))
    };
    let out = run::run(&case, &pulse, None).expect("run");
    let (b, h) = (&out.bodies[0], &out.histories[0]);
    assert!(
        h.ledger_defect < 1e-8,
        "relative ledger defect {:e}",
        h.ledger_defect
    );
    assert!(h.events.iter().any(|e| e.kind == "stop-impact"));
    assert_eq!(b.state.mode, Mode::Seated);
    assert!(b.state.ledger.impact > 0.0 && b.state.ledger.friction < 0.0);
}

#[test]
fn the_spring_mass_slows_the_oscillation_by_rayleighs_third() {
    // a 2 kg plate on a 6 kg spring: m_eff = 2 + 6/3 = 4 kg
    let k = 1.0e4f64;
    let mut b = body(
        r#"
name = "m"
mass = 2.0
lift = [0.0, 1.0]
start = { lift = 0.3 }
load = { force = 5000.0 }
gravity = [0.0, -9.81, 0.0]
[[springs]]
name = "s"
type = "linear"
k = 1.0e4
mass = 6.0
"#,
    );
    assert!((b.inertia - 4.0).abs() < 1e-12, "inertia {}", b.inertia);
    assert!((b.spring_mass - 2.0).abs() < 1e-12);
    // gravity: the plate and half of the spring's weight
    let x_eq = (5000.0 - (2.0 + 3.0) * 9.81) / k;
    let w = (k / 4.0).sqrt();
    let period = 2.0 * std::f64::consts::PI / w;
    let dt = period / 400.0;
    let mut worst: f64 = 0.0;
    let mut n = 0u64;
    while b.state.time < 2.0 * period {
        n += 1;
        let target = n as f64 * dt;
        let step = target - b.state.time;
        b.advance(step, &no_flow, &mut Vec::new());
        b.state.time = target;
        let exact = x_eq - (x_eq - 0.3) * (w * target).cos();
        worst = worst.max((b.state.lift - exact).abs());
    }
    assert!(worst < 1e-8, "lift error {worst:e}");
}

#[test]
fn a_conical_spring_on_its_large_end_moves_more_of_its_mass_than_a_cylindrical_one() {
    use foehncraft_structure::body::spring::Conical;
    let cyl = Conical {
        r1: 0.05,
        r2: 0.05,
        n: 5.0,
        g: 0.005,
        c: 1.0,
        s0: 0.0,
    };
    assert!(
        (cyl.mass_share() - 1.0 / 3.0).abs() < 1e-4,
        "{}",
        cyl.mass_share()
    );
    let cone = Conical {
        r1: 0.03,
        ..cyl.clone()
    };
    // the large coils near the fixed base deflect most: the coils above
    // them already move with much of the end's speed
    let s = cone.mass_share();
    assert!(s > 1.0 / 3.0 && s < 0.5, "share {s}");
    // a given share wins
    let b = body(
        r#"
name = "m"
mass = 1.0
lift = [0.0, 0.1]
[[springs]]
name = "s"
type = "conical"
wire = 0.008
diameters = [0.06, 0.12]
coils = 5
shear_modulus = 79.3e9
pitch_gap = 0.006
mass = 0.9
mass_share = 0.5
"#,
    );
    assert!((b.inertia - 1.45).abs() < 1e-12);
}

#[test]
fn spring_masses_that_cannot_move_with_the_body_are_refused() {
    for text in [
        // a gap: the spring is not attached yet
        "name = \"m\"\nmass = 1.0\nlift = [0.0, 0.1]\n[[springs]]\nname = \"s\"\ntype = \"linear\"\nk = 1e4\ngap = 0.01\nmass = 0.5\n",
        // share outside [0, 1]
        "name = \"m\"\nmass = 1.0\nlift = [0.0, 0.1]\n[[springs]]\nname = \"s\"\ntype = \"linear\"\nk = 1e4\nmass = 0.5\nmass_share = 1.5\n",
        // a share without a mass
        "name = \"m\"\nmass = 1.0\nlift = [0.0, 0.1]\n[[springs]]\nname = \"s\"\ntype = \"linear\"\nk = 1e4\nmass_share = 0.5\n",
        // a hinged body
        "name = \"m\"\nmotion = \"rotation\"\ninertia = 1.0\nhinge = [0.0, 0.0, 0.0]\naxis = [0.0, 0.0, 1.0]\nlift = [0.0, 0.5]\n[[springs]]\nname = \"s\"\ntype = \"linear\"\nk = 1e4\nmass = 0.5\n",
    ] {
        let e = body_err(text);
        assert_eq!(e.code, codes::BODY, "{e}");
    }
}
