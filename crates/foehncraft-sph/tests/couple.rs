//! The particles in a given flow (stage S5).

use foehncraft_sph::case::Case;
use foehncraft_sph::couple::{Around, Coupled, Sample, Zone};
use std::path::Path;

struct Given<F, G>(F, G);

impl<F: Fn([f64; 3]) -> Sample + Sync, G: Fn([f64; 3]) -> f64 + Sync> Around for Given<F, G> {
    fn sample(&self, x: [f64; 3]) -> Sample {
        self.0(x)
    }
    fn gas_pressure(&self, x: [f64; 3]) -> f64 {
        self.1(x)
    }
}

fn case(text: &str) -> Case {
    Case::from_toml(text, Path::new(".")).unwrap()
}

/// A stream through the zone: as much comes in as goes out, and the liquid
/// inside keeps its velocity and its amount.
#[test]
fn a_stream_passes_the_zone() {
    let c = case(
        r#"
        case_format = "sph-0.1"
        [sph]
        dimension = 2
        spacing = 0.02
        max_speed = 1.0
        domain = [[-1.0, 0.0, 0.0], [2.0, 0.4, 0.0]]
        [fluid]
        density = 1000.0
        [[fill]]
        shape = "box"
        lower = [-1.0, 0.0, 0.0]
        upper = [2.0, 0.4, 0.0]
        velocity = [1.0, 0.0, 0.0]
        [[wall]]
        name = "channel"
        shape = "box"
        solid = "outside"
        lower = [-1.5, 0.0, 0.0]
        upper = [2.5, 0.4, 0.0]
        [time]
        end = 1.0
        "#,
    );
    let zone = Zone {
        lower: [0.0, 0.0, 0.0],
        upper: [1.0, 0.4, 0.0],
        open: [[true, true], [false, false], [false, false]],
    };
    let mut s = Coupled::new(&c, Some(zone)).unwrap();
    let around = Given(
        |_| Sample {
            v: [1.0, 0.0, 0.0],
            p: Some(0.0),
            liquid: 1.0,
        },
        |_| 0.0,
    );
    let first = s.counts().particles;
    for k in 1..=20 {
        s.advance_to(0.05 * f64::from(k), &around).unwrap();
    }
    let n = s.counts();
    println!("{first} {n:?}");
    assert!((n.particles as f64 / first as f64 - 1.0).abs() < 0.02);
    // 1 m of a channel 0.4 m high: 1000 particles
    assert!((n.entered as f64 - 1000.0).abs() < 25.0, "{}", n.entered);
    let points: Vec<[f64; 3]> = (0..40)
        .map(|k| [0.0125 + 0.025 * f64::from(k), 0.21, 0.0])
        .collect();
    for (x, q) in points.iter().zip(s.onto(&points, &[0.025; 40])) {
        assert!(q.liquid > 0.98, "{x:?} {q:?}");
        assert!(
            (q.v[0] - 1.0).abs() < 0.03 && q.v[1].abs() < 0.03,
            "{x:?} {q:?}"
        );
    }
}

/// A round drop in a gas with the pressure gradient ρ a: all of it gets the
/// acceleration a.
#[test]
fn the_gas_pushes_a_drop() {
    let c = case(
        r#"
        case_format = "sph-0.1"
        [sph]
        dimension = 2
        spacing = 0.005
        start = "packed"
        max_speed = 1.0
        domain = [[-1.0, -1.0, 0.0], [1.0, 1.0, 0.0]]
        [fluid]
        density = 1000.0
        [[fill]]
        shape = "cylinder"
        center = [0.0, 0.0, 0.0]
        axis = [0.0, 0.0, 1.0]
        radius = 0.1
        [time]
        end = 1.0
        "#,
    );
    let mut s = Coupled::new(&c, None).unwrap();
    let around = Given(|_| Sample::default(), |x: [f64; 3]| 1000.0 * (0.2 - x[0]));
    s.advance_to(0.1, &around).unwrap();
    let f = s.frame();
    let mean = |d: usize| f.v[..f.liquid].iter().map(|v| v[d]).sum::<f64>() / f.liquid as f64;
    println!("{} {} {:?}", mean(0), mean(1), s.counts());
    assert!((mean(0) / 0.1 - 1.0).abs() < 0.03, "{}", mean(0));
    assert!(mean(1).abs() < 0.003, "{}", mean(1));
}
