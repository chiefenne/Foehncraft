//! Verification of the structural side of the coupling with a flow (stage
//! MS6): the map between the points of a flow mesh and beams, shells and
//! solids (a rigid motion is reproduced, forces and moments are kept, the
//! work on both sides is the same number), the coupled step against the
//! structure's own time integration, its energy balance and its restart.

use foehncraft_structure::added_mass::Learnt;
use foehncraft_structure::case::{self, Case};
use foehncraft_structure::coupling::{Coupled, March};
use foehncraft_structure::interface::Interface;
use foehncraft_structure::model::DOFS;

const BEAM: &str = r#"
[materials.steel]
young = 206e9
poisson = 0.3
density = 7850.0
[sections.reed]
shape = "rectangle"
width = 6e-3
thickness = 0.2e-3
[[beams]]
name = "reed"
from = [0.0, 0.0, 0.0]
to = [0.03, 0.0, 0.0]
elements = 12
section = "reed"
material = "steel"
[points]
tip = [0.03, 0.0, 0.0]
"#;

const PLATE: &str = r#"
[materials.steel]
young = 206e9
poisson = 0.3
density = 7850.0
[[plates]]
name = "reed"
origin = [0.0, -3e-3, 0.0]
edge_a = [0.03, 0.0, 0.0]
edge_b = [0.0, 6e-3, 0.0]
divisions = [10, 4]
thickness = 0.2e-3
material = "steel"
[points]
tip = [0.03, 0.0, 0.0]
"#;

const SOLID: &str = r#"
[materials.steel]
young = 206e9
poisson = 0.3
density = 7850.0
[[solids]]
name = "reed"
material = "steel"
[solids.block]
origin = [0.0, -3e-3, -0.1e-3]
size = [0.03, 6e-3, 0.2e-3]
divisions = [10, 4, 1]
[points]
tip = [0.03, 0.0, 0.1e-3]
"#;

/// Points on the two faces of the reed and on its end.
fn points() -> Vec<[f64; 3]> {
    let mut p = Vec::new();
    for i in 0..=13 {
        for j in 0..=4 {
            for z in [-0.1e-3, 0.1e-3] {
                p.push([0.03 * f64::from(i) / 13.0, -3e-3 + 1.5e-3 * f64::from(j), z]);
            }
        }
    }
    p.push([0.03, 0.4e-3, 0.03e-3]);
    p
}

fn with(text: &str, more: &str) -> Case {
    Case::from_toml(&format!("{text}\n{more}")).unwrap()
}

/// A deterministic number in [-1, 1].
fn noise(i: usize) -> f64 {
    (((i * 7919 + 13) % 1000) as f64) / 500.0 - 1.0
}

/// A small rigid motion u = c + w × x of the structure moves the points
/// rigidly, and the forces on the points give the structure the same work
/// for any displacement, so the same total force and moment.
#[test]
fn the_map_keeps_rigid_motion_and_work() {
    let (c, w) = ([1e-3, -2e-3, 3e-3], [0.02, -0.03, 0.05]);
    let rigid = |x: [f64; 3]| -> [f64; 3] {
        [
            c[0] + w[1] * x[2] - w[2] * x[1],
            c[1] + w[2] * x[0] - w[0] * x[2],
            c[2] + w[0] * x[1] - w[1] * x[0],
        ]
    };
    for (name, text) in [("beam", BEAM), ("plate", PLATE), ("solid", SOLID)] {
        let built = case::build(&with(text, "")).unwrap();
        let sys = built.model.assemble();
        let pts = points();
        // (a beam reaches as far as half its width)
        let map = Interface::new(&built.model, &sys, &pts, 3.2e-3).unwrap();
        let mut full = vec![0.0; DOFS * built.model.nodes.len()];
        for (n, x) in built.model.nodes.iter().enumerate() {
            let u = rigid(*x);
            for k in 0..3 {
                full[DOFS * n + k] = u[k];
                full[DOFS * n + 3 + k] = w[k];
            }
        }
        let u = sys.restrict(&full);
        let d = map.displace(&u);
        for (i, x) in pts.iter().enumerate() {
            let want = rigid(*x);
            for k in 0..3 {
                assert!(
                    (d[3 * i + k] - want[k]).abs() < 1e-13,
                    "{name}: point {i} axis {k}: {} against {}",
                    d[3 * i + k],
                    want[k]
                );
            }
        }
        // the same work for a displacement that is not rigid
        let u: Vec<f64> = (0..u.len()).map(noise).collect();
        let force: Vec<f64> = (0..d.len()).map(|i| noise(i + 5)).collect();
        let d = map.displace(&u);
        let f = map.collect(&force, u.len());
        let on_points: f64 = d.iter().zip(&force).map(|(a, b)| a * b).sum();
        let on_model: f64 = u.iter().zip(&f).map(|(a, b)| a * b).sum();
        assert!(
            (on_points - on_model).abs() < 1e-12 * on_points.abs().max(1.0),
            "{name}: work {on_points} against {on_model}"
        );
    }
}

/// A wall that does not lie on the structure is an error that says where.
#[test]
fn a_wall_off_the_structure_is_refused() {
    let built = case::build(&with(BEAM, "")).unwrap();
    let sys = built.model.assemble();
    let e = Interface::new(&built.model, &sys, &[[0.01, 0.0, 2e-3]], 0.2e-3).unwrap_err();
    assert!(
        e.message.contains("2.000e-3 m from the structure"),
        "{}",
        e.message
    );
}

fn coupled(rho_infinity: f64, dynamic: bool) -> Coupled {
    let clamp = "[[clamps]]\nat = [0.0, 0.0, 0.0]\nnormal = \"z\"\nline = \"y\"\n";
    let pts: Vec<[f64; 3]> = (0..=12)
        .map(|i| [0.03 * f64::from(i) / 12.0, 0.0, 0.0])
        .collect();
    Coupled::new(
        &with(BEAM, clamp),
        &pts,
        None,
        March {
            dynamic,
            rho_infinity,
        },
        0.0,
    )
    .unwrap()
}

/// The force of a spring-like fluid at the end of the step: it pushes back.
fn fluid(d: &[f64]) -> Vec<f64> {
    (0..d.len())
        .map(|i| if i % 3 == 2 { 1e-3 - 0.5 * d[i] } else { 0.0 })
        .collect()
}

/// Marches with plain passes to round-off (the fluid is soft).
fn march(c: &mut Coupled, steps: usize, dt: f64) {
    for _ in 0..steps {
        let t1 = c.time() + dt;
        let mut x = c.begin(t1).unwrap();
        for _ in 0..60 {
            let g = c.pass(t1, &fluid(&x)).unwrap();
            let r = g
                .iter()
                .zip(&x)
                .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
            x = g;
            if r < 1e-18 {
                break;
            }
        }
        c.accept();
    }
}

/// With ρ∞ = 1 the work of the flow is the energy of the structure, to
/// round-off; with ρ∞ < 1 the scheme keeps a small part (its damping, and
/// the energy it stores in the acceleration). The velocity and
/// the acceleration that the flow takes for the end displacement are those
/// of the structure.
#[test]
fn the_energy_of_a_coupled_march_closes() {
    let mut c = coupled(1.0, true);
    c.release();
    // (the first step is backward Euler, which takes energy)
    march(&mut c, 1, 5e-5);
    let first = c.energy().numerical();
    march(&mut c, 200, 5e-5);
    let e = c.energy();
    assert!(e.flow.abs() > 0.0 && e.kinetic > 0.0 && e.strain > 0.0);
    assert!(
        (e.numerical() - first).abs() < 1e-9 * (e.kinetic + e.strain),
        "{e:?}, defect {:e} after {first:e}",
        e.numerical()
    );
    let mut c = coupled(0.5, true);
    c.release();
    march(&mut c, 200, 5e-5);
    let e = c.energy();
    assert!(
        e.numerical().abs() < 0.01 * (e.kinetic + e.strain),
        "{e:?}, defect {:e}",
        e.numerical()
    );
    // kinematics of the end state of one more step
    let t1 = c.time() + 5e-5;
    let old = c.named_points()[0][2];
    let g = c.pass(t1, &fluid(&c.displacement())).unwrap();
    let (v, _) = c.kinematics(&g, t1);
    c.accept();
    let mean = (c.named_points()[0][2] - old) / 5e-5;
    let tip = v[v.len() - 1];
    assert!(
        (tip - mean).abs() < 0.2 * mean.abs() + 1e-6,
        "{tip} against {mean}"
    );
}

/// The march goes on bit for bit from its saved state, and the static
/// structure ends where the dynamic one swings about.
#[test]
fn a_restart_goes_on_bit_for_bit() {
    let mut a = coupled(0.8, true);
    a.release();
    march(&mut a, 40, 5e-5);
    let text = serde_json::to_string(&a.save()).unwrap();
    march(&mut a, 40, 5e-5);
    let mut b = coupled(0.8, true);
    b.restore(serde_json::from_str(&text).unwrap()).unwrap();
    march(&mut b, 40, 5e-5);
    assert_eq!(a.named_points(), b.named_points());
    assert_eq!(a.energy(), b.energy());

    let mut s = coupled(0.8, false);
    s.release();
    march(&mut s, 1, 1.0);
    let end = s.named_points()[0][2];
    let mut d = coupled(1.0, true);
    d.release();
    let (mut sum, n) = (0.0, 2000);
    for _ in 0..n {
        march(&mut d, 1, 5e-5);
        sum += d.named_points()[0][2] / f64::from(n);
    }
    assert!((sum / end - 1.0).abs() < 0.03, "{sum} against {end}");
}

/// A reed in a liquid with 40 times its mass, thrown back onto its seat by
/// a load that turns round: with the answer of the liquid learnt from the
/// passes the contact settles in a few of them, and the end is that of the
/// coupled equations (the last pass repeats itself).
#[test]
fn a_light_reed_lands_on_its_seat_in_a_heavy_liquid() {
    let text = "[[clamps]]\nat = [0.0, 0.0, 0.0]\nnormal = \"z\"\nline = \"y\"\n\
        [[contacts]]\nname = \"seat\"\npart = \"reed\"\npoint = [0.0, 0.0, 0.0]\n\
        normal = [0.0, 0.0, 1.0]\n";
    let pts: Vec<[f64; 3]> = (0..=36)
        .map(|i| [0.03 * f64::from(i) / 36.0, 0.0, 0.0])
        .collect();
    let march = March {
        dynamic: true,
        rho_infinity: 0.5,
    };
    let case = with(&BEAM.replace("elements = 12", "elements = 36"), text);
    let mut c = Coupled::new(&case, &pts, None, march, 0.0).unwrap();
    assert!(c.takes_around());
    c.release();
    let n = pts.len();
    // 40 times the mass of the reed, spread over its neighbours too
    let m = 40.0 * 7850.0 * 6e-3 * 0.2e-3 * 0.03 / n as f64;
    let liquid = |c: &Coupled, x: &[f64], t1: f64| -> Vec<f64> {
        let (_, a) = c.kinematics(x, t1);
        let load = if t1 < 4e-3 { 0.1 } else { -0.1 };
        let mut f = vec![0.0; 3 * n];
        for i in 0..n {
            let near = |j: usize| a.get(3 * j + 2).copied().unwrap_or(0.0);
            let left = if i > 0 { near(i - 1) } else { 0.0 };
            f[3 * i + 2] = load / n as f64 - m * (0.5 * near(i) + 0.25 * (left + near(i + 1)));
        }
        f
    };
    let mut learnt = Learnt::new(4);
    let mut before = c.displacement();
    let (dt, mut most, mut high, mut landed) = (1e-4, 0, 0.0_f64, 0);
    for step in 0..200 {
        let t1 = c.time() + dt;
        let old = c.displacement();
        let mut x = c.begin(t1).unwrap();
        if c.touching().contains(&true) {
            x = old.iter().zip(&before).map(|(a, b)| 2.0 * a - b).collect();
        }
        before = old.clone();
        for pass in 1.. {
            let f = liquid(&c, &x, t1);
            learnt.see(&x, &f);
            let g = c.pass_in(t1, &f, &x, &learnt.model()).unwrap();
            let far = |a: &[f64], b: &[f64]| -> f64 {
                a.iter().zip(b).map(|(a, b)| (a - b).powi(2)).sum::<f64>()
            };
            let done = far(&g, &x) <= 1e-8 * far(&g, &old) + 1e-24;
            x = g;
            if done {
                most = most.max(pass);
                break;
            }
            assert!(pass < 25, "step {step} does not settle");
        }
        learnt.finish();
        c.accept();
        let tip = c.named_points()[0][2];
        high = high.max(tip);
        assert!(tip > -2e-6, "step {step}: the tip at {tip}");
        let shut = c.touching().iter().filter(|t| **t).count();
        landed = landed.max(if step > 45 { shut } else { 0 });
    }
    println!("at most {most} passes, tip up to {high:e} m, {landed} contacts");
    assert!(high > 1e-4 && landed > 10, "{high} {landed}");
}
