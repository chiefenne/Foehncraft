//! A particle that got into a wall comes out again, without a burst: inside
//! a solid every motion comes nearer to some of its particles, so that its
//! density could only rise, and it left at more than the speed of sound.

use super::*;
use crate::fill;
use std::path::Path;

/// A particle in the middle of a bar as thin as the tip of a tooth (three
/// spacings), on the way in.
#[test]
fn a_particle_inside_a_wall_comes_out() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/sph");
    let text = std::fs::read_to_string(dir.join("drum_with_bars.toml")).unwrap();
    // the first of the three bars, which turn round the drum
    let bar = "center = [0.00000000, 0.06000000, 0.0]";
    let (before, after) = text.split_once(bar).unwrap();
    let after = after.replacen("radius = 0.013", "radius = 0.0023", 1);
    let c = Case::from_toml(&format!("{before}{bar}{after}"), &dir).unwrap();
    let (radius, dx, omega) = (0.0023, c.sph.spacing, 12.0_f64);
    let mut s = Solver::<f64>::new(&c, fill::start(&c).unwrap(), None).unwrap();
    for _ in 0..10 {
        s.advance().unwrap();
    }
    let middle = |t: f64| {
        let a = omega * t;
        [-0.06 * a.sin(), 0.06 * a.cos()]
    };
    let (m, id) = (middle(s.time), s.liquid.id[0]);
    s.liquid.x[0] = [m[0] - 0.2 * dx, m[1], 0.0];
    s.liquid.v[0] = [1.0, -0.5, 0.0];
    s.rebuild().unwrap();
    let (mut fastest, mut densest, mut out) = (0.0_f64, 0.0_f64, 0.0_f64);
    for _ in 0..300 {
        s.advance().unwrap();
        let i = s.liquid.id.iter().position(|&k| k == id).unwrap();
        let (x, v, m) = (s.liquid.x[i], s.liquid.v[i], middle(s.time));
        out = (x[0] - m[0]).hypot(x[1] - m[1]) - radius;
        fastest = fastest.max(v[0].hypot(v[1]));
        densest = densest.max(s.liquid.rho[i] / c.fluid.density);
    }
    println!("out by {out:.2e} m, fastest {fastest:.2} m/s, densest {densest:.4}");
    assert!(out > -0.25 * dx, "still inside by {:.2e} m", -out);
    // (the speed of sound is 20 m/s, ten times the largest of the case)
    assert!(fastest < 10.0, "thrown out at {fastest} m/s");
    assert!(densest < 1.101, "density {densest} of rest");
}

/// The pair sums never read more tension than `tension` allows, also from
/// the density half a step on, which can lie far below its limit.
#[test]
fn the_forces_see_no_more_tension_than_the_limit() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/sph");
    // (a checkout on Windows ends its lines with CR LF)
    let text = std::fs::read_to_string(dir.join("drum_with_bars.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let text = text.replacen(
        "viscosity = 0.03\n",
        "viscosity = 0.03\ntension = 1000.0\n",
        1,
    );
    let c = Case::from_toml(&text, &dir).unwrap();
    let mut s = Solver::<f64>::new(&c, fill::start(&c).unwrap(), None).unwrap();
    s.liquid.rho[0] = 0.9 * c.fluid.density;
    s.offsets();
    let p = s.pack.x[0][3];
    assert!((p + 1000.0).abs() < 1e-6, "{p} Pa");
}
