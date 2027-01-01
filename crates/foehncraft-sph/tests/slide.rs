//! Thick liquids that slide along walls (`[wall.slip]`, step 42).

use crate::checks::{Keep, case};
use foehncraft_sph::Error;
use foehncraft_sph::case::{Backend, Case};
use foehncraft_sph::detail::{Layout, Row};
use foehncraft_sph::slip::Slides;
use foehncraft_sph::solve::{Frame, Monitor, Observer, run};
use std::f64::consts::PI;

const OIL: &str = "rotating_cylinders_slip.toml";
const PASTE: &str = "paste_slides_down.toml";
/// Inner and outer radius (m) and the turning of the inner cylinder (1/s).
const TURNING: [f64; 3] = [0.05, 0.1, 10.0];

fn go(c: &Case) -> Keep {
    let mut k = Keep::default();
    run(c, &mut k).unwrap();
    k
}

fn slides(m: &Monitor) -> &Slides {
    m.slides.as_ref().unwrap()
}

/// Oil of viscosity `mu` that slides between two cylinders, slip length over
/// gap `b`, particles of the size `dx`, until `end`: the torques, the power and the profile are those of u = A r + B/r.
fn cylinders(b: f64, mu: f64, dx: f64, end: f64) {
    let [inner, outer, omega] = TURNING;
    let length = b * (outer - inner);
    let beta = format!("friction = {:?}", mu / length);
    let old = "friction = 200.0";
    let c = case(
        OIL,
        &[
            ("spacing = 0.004", &format!("spacing = {dx}")),
            ("viscosity = 10.0", &format!("viscosity = {mu:?}")),
            (old, "friction = nan"),
            (old, &beta),
            ("friction = nan", &beta),
            ("end = 3.0", &format!("end = {end:?}")),
            ("every = 0.01", &format!("every = {:?}", end / 60.0)),
        ],
    );
    let k = go(&c);
    let late: Vec<_> = k.rows.iter().filter(|m| m.time > 0.7 * end).collect();
    let mean =
        |of: &dyn Fn(&Monitor) -> f64| late.iter().map(|m| of(m)).sum::<f64>() / late.len() as f64;
    // the stress is 2 mu B/r^2; at the walls it is beta times the slip
    let ring = 1.0 / inner.powi(2) - 1.0 / outer.powi(2);
    let swirl = omega / (ring + 2.0 * length * (1.0 / inner.powi(3) + 1.0 / outer.powi(3)));
    let torque = 4.0 * PI * mu * swirl;
    let turn = swirl / outer.powi(2) * (2.0 * length / outer - 1.0);
    let on = [
        mean(&|m| slides(m).walls[0].torque[2]) / torque,
        mean(&|m| -slides(m).walls[1].torque[2]) / torque,
    ];
    let given = mean(&|m| slides(m).walls.iter().map(|w| w.power).sum());
    let heat = mean(&|m| slides(m).viscous + slides(m).walls.iter().map(|w| w.heat).sum::<f64>());
    let f = k.last.unwrap();
    let square: f64 = (f.x[..f.liquid].iter().zip(&f.v))
        .map(|(x, v)| {
            let r = x[0].hypot(x[1]);
            ((x[0] * v[1] - x[1] * v[0]) / r - turn * r - swirl / r).powi(2)
        })
        .sum();
    let rms = (square / f.liquid as f64).sqrt() / (inner * omega);
    println!(
        "b {b}: torques {on:.4?}, power over heat {:.5}, velocity {rms:.4}",
        given / heat
    );
    for t in on {
        assert!((t - 1.0).abs() < 0.02, "{t}");
    }
    assert!((on[0] - on[1]).abs() < 1e-3);
    assert!((given / heat - 1.0).abs() < 1e-3);
    assert!(rms < 0.01, "{rms}");
}

/// Little slip (16 particles over the gap; 4 % too little torque with 8).
#[test]
fn oil_slides_a_little_between_cylinders() {
    cylinders(0.1, 100.0, 0.003125, 0.3);
}

/// The slip length is as wide as the gap.
#[test]
fn oil_slides_between_cylinders() {
    cylinders(1.0, 10.0, 0.00625, 3.0);
}

/// Keeps the last numbers of `sph_loads.csv` and `sph_budget.csv` too.
#[derive(Default)]
struct Watch {
    keep: Keep,
    last: Option<Row>,
}

impl Observer for Watch {
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
        self.keep.monitor(m)
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        self.keep.frame(f)
    }
    fn detail(&mut self, _: &Layout, r: &Row) -> Result<(), Error> {
        self.last = Some(r.clone());
        Ok(())
    }
}

/// The friction of the slip is in the loads of the walls, in the friction of
/// their parts, and in the budget of the angular momentum.
#[test]
fn the_shares_of_the_loads_hold_the_slip() {
    let c = case(
        OIL,
        &[
            ("spacing = 0.004", "spacing = 0.00625"),
            ("viscosity = 10.0", "viscosity = 100.0"),
            ("friction = 200.0", "friction = nan"),
            ("friction = 200.0", "friction = 2000.0"),
            ("friction = nan", "friction = 2000.0"),
            ("end = 3.0", "end = 0.3"),
        ],
    );
    let mut k = Watch::default();
    run(&c, &mut k).unwrap();
    let (m, r) = (k.keep.rows.last().unwrap(), k.last.unwrap());
    for (w, slid) in slides(m).walls.iter().enumerate() {
        let of = |kind: usize| -> f64 {
            (r.parts.iter().filter(|p| p.at.0 == w))
                .filter_map(|p| p.loads.as_ref())
                .map(|l| l[kind].torque[2])
                .sum()
        };
        let all: f64 = (0..4).map(of).sum();
        println!("wall {w}: {:.3} {:.3} {:.3}", of(2), all, slid.torque[2]);
        assert!((of(2) / slid.torque[2] - 1.0).abs() < 0.01);
        assert!((all / m.loads[w].torque[2] - 1.0).abs() < 1e-9);
    }
    let [_, walls, _, rest] = r.budget.terms.unwrap();
    println!("budget: walls {walls:.4}, rest {rest:.4}");
    assert!(rest.abs() < 0.02 * slides(m).walls[0].torque[2].abs());
}

/// A liquid that turns with its walls feels no friction. (The oil is thick
/// and slow here: the pressure forces of a fast rotation do not keep the
/// angular momentum to this order, with or without slip.)
#[test]
fn no_friction_in_a_solid_rotation() {
    let c = case(
        OIL,
        &[
            ("spacing = 0.004", "spacing = 0.00625"),
            ("viscosity = 10.0", "viscosity = 100.0"),
            (
                "radius = 0.1\n\n[[wall]]",
                "radius = 0.1\nomega = [0.0, 0.0, 1.0]\n\n[[wall]]",
            ),
            (
                "radius = 0.1\n\n[wall.slip]",
                "radius = 0.1\nomega = [0.0, 0.0, 1.0]\n\n[wall.slip]",
            ),
            ("omega = [0.0, 0.0, 10.0]", "omega = [0.0, 0.0, 1.0]"),
            ("end = 3.0", "end = 1.0"),
        ],
    );
    let k = go(&c);
    // (4.2 N m per metre where the outer cylinder stands and holds the oil;
    // the particles of the start find their places first)
    let late: Vec<_> = k.rows.iter().filter(|m| m.time > 0.5).collect();
    for w in 0..2 {
        let torque = late.iter().map(|m| slides(m).walls[w].torque[2]);
        let torque = torque.sum::<f64>() / late.len() as f64;
        println!("torque {torque:.2e}");
        assert!(torque.abs() < 4e-3, "{torque}");
    }
}

/// Stiff paste slides down a slope as a block: its weight against the
/// friction gives the speed. It stays where the slope holds it.
#[test]
fn a_block_of_paste_slides_down() {
    let c = case(PASTE, &[("end = 0.4", "end = 0.2")]);
    let k = go(&c);
    let m = k.rows.last().unwrap();
    let f = k.last.unwrap();
    let speed = f.v[..f.liquid].iter().map(|v| v[0]).sum::<f64>() / f.liquid as f64;
    let exact = 0.2 * (1.0 - (-m.time * 490.5 / 20.0).exp());
    let w = &slides(m).walls[0];
    println!(
        "speed {speed:.4} of {exact:.4} m/s, wetted {:.4} m",
        w.wetted
    );
    assert!((speed / exact - 1.0).abs() < 0.05, "{speed} for {exact}");
    assert!((w.wetted / 0.08 - 1.0).abs() < 0.03, "{}", w.wetted);
    assert!((w.speed / speed - 1.0).abs() < 0.01);

    let c = case(
        PASTE,
        &[
            ("[wall.slip]\nfriction = 490.5\n", ""),
            ("end = 0.4", "end = 0.2"),
        ],
    );
    let m = go(&c).rows.pop().unwrap();
    assert!(m.slides.is_none());
    assert!(m.max_speed < 0.002, "{}", m.max_speed);
}

/// The same in three dimensions, with five particles over the height.
#[test]
fn a_block_of_paste_slides_down_in_3d() {
    let c = case(
        PASTE,
        &[
            ("dimension = 2", "dimension = 3"),
            ("spacing = 0.002", "spacing = 0.004"),
            ("upper = [0.08, 0.02, 0.0]", "upper = [0.04, 0.02, 0.04]"),
            (
                "lower = [-0.05, -0.02, 0.0]",
                "lower = [-0.05, -0.02, -0.04]",
            ),
            ("upper = [0.3, 0.0, 0.0]", "upper = [0.15, 0.0, 0.08]"),
            ("end = 0.4", "end = 0.12"),
        ],
    );
    let k = go(&c);
    let m = k.rows.last().unwrap();
    let w = &slides(m).walls[0];
    let exact = 0.2 * (1.0 - (-m.time * 490.5 / 20.0).exp());
    println!(
        "speed {:.4} of {exact:.4} m/s, wetted {:.3e} m2",
        w.speed, w.wetted
    );
    assert!((w.speed / exact - 1.0).abs() < 0.05, "{}", w.speed);
    assert!((w.wetted / 0.0016 - 1.0).abs() < 0.05, "{}", w.wetted);
    assert!(w.force[2].abs() < 1e-3 * w.force[0]);
}

/// The same bits on any number of threads.
#[test]
fn slip_does_not_depend_on_the_threads() {
    let c = case(OIL, &[("end = 3.0", "end = 0.02")]);
    let of = |n: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(n).build();
        let k = pool.unwrap().install(|| go(&c));
        (k.last.unwrap().v, k.rows.last().unwrap().slides.clone())
    };
    assert_eq!(of(1), of(3));
}

/// What slip does not go with is refused by name.
#[test]
fn slip_beside_what_it_does_not_go_with_is_refused() {
    let text = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../examples/cases/sph")
            .join(OIL),
    )
    .unwrap()
    .replace("\r\n", "\n");
    for (a, b, what) in [
        ("friction = 200.0", "friction = -1.0", "not below 0"),
        (
            "walls = \"no-slip\"",
            "walls = \"no-slip\"\nviscous = \"stress\"",
            "explicit",
        ),
        ("viscosity = 10.0", "viscosity = 0.0", "without viscosity"),
    ] {
        let e = Case::from_toml(&text.replacen(a, b, 1), std::path::Path::new(".")).unwrap_err();
        assert!(e.code == "SPH008" && e.message.contains(what), "{e}");
    }
    let mut c = case(OIL, &[]);
    c.run.backend = Backend::CpuKernels;
    let e = run(&c, &mut Keep::default()).unwrap_err();
    assert_eq!(e.code, "SPH005", "{e}");
}
