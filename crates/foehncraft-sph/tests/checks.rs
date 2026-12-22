use foehncraft_sph::Error;
use foehncraft_sph::case::Case;
use foehncraft_sph::fill;
use foehncraft_sph::solve::{Frame, Monitor, Observer, Summary, run};
use std::path::Path;

/// Keeps what a run reports.
#[derive(Default)]
struct Keep {
    rows: Vec<Monitor>,
    last: Option<Frame>,
}

impl Observer for Keep {
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
        self.rows.push(m.clone());
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        self.last = Some(f.clone());
        Ok(())
    }
}

fn case(file: &str, change: &[(&str, &str)]) -> Case {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/sph");
    // Git on Windows checks the case files out with CRLF
    let mut text = std::fs::read_to_string(dir.join(file))
        .unwrap()
        .replace("\r\n", "\n");
    for (a, b) in change {
        assert!(text.contains(a), "{file}: no `{a}`");
        text = text.replacen(a, b, 1);
    }
    Case::from_toml(&text, &dir).unwrap()
}

fn go(c: &Case) -> (Keep, Summary) {
    let mut k = Keep::default();
    let s = run(c, &mut k).unwrap();
    assert_eq!(s.lost, 0);
    (k, s)
}

/// Water at rest stays at rest with the hydrostatic pressure, with both
/// stabilisations, both precisions and without shifting.
#[test]
fn still_water_keeps_the_hydrostatic_pressure() {
    for extra in [
        "",
        "stabilisation = \"delta\"\n",
        "precision = \"f64\"\n",
        "shifting = false\n",
    ] {
        let c = case(
            "still_water.toml",
            &[("spacing = 0.02\n", &format!("spacing = 0.02\n{extra}"))],
        );
        let (k, _) = go(&c);
        let f = k.last.unwrap();
        let square: f64 = (0..f.liquid)
            .map(|i| ((f.p[i] - 9810.0 * (0.5 - f.x[i][1])) / 4905.0).powi(2))
            .sum();
        let rms = (square / f.liquid as f64).sqrt();
        let (a, b) = (&k.rows[0], k.rows.last().unwrap());
        let rise = (b.potential / a.potential - 1.0).abs();
        println!(
            "{extra:?}: pressure {rms:.4}, speed {:.4}, energy {rise:.5}",
            b.max_speed
        );
        // of the pressure at the bottom, of 2 √(g H) = 4.4 m/s
        assert!(rms < 0.02, "{extra}: {rms}");
        assert!(b.max_speed < 0.13, "{extra}: {}", b.max_speed);
        assert!(rise < 3e-3, "{extra}: {rise}");
        let weight = b.loads[0].force[1] / -(9810.0 * 0.5);
        assert!((weight - 1.0).abs() < 0.03, "{extra}: {weight}");
    }
}

/// The torque on two cylinders with liquid between them against the exact
/// 4 π μ Ω r₁² r₂² / (r₂² − r₁²), and the velocity profile.
#[test]
fn rotating_cylinders_torque_and_profile() {
    let c = case(
        "rotating_cylinders.toml",
        &[("spacing = 0.002", "spacing = 0.004")],
    );
    let (k, _) = go(&c);
    let exact = 4.0 * std::f64::consts::PI * 1.0 * 0.01 * 0.0025 * 10.0 / 0.0075;
    let late: Vec<&Monitor> = k.rows.iter().filter(|m| m.time > 1.0).collect();
    let mean =
        |w: usize| late.iter().map(|m| m.loads[w].torque[2]).sum::<f64>() / late.len() as f64;
    let (outer, inner) = (mean(0) / exact, -mean(1) / exact);
    let f = k.last.unwrap();
    let mut square = 0.0;
    for i in 0..f.liquid {
        let (x, v) = (f.x[i], f.v[i]);
        let r = x[0].hypot(x[1]);
        let u = (x[0] * v[1] - x[1] * v[0]) / r;
        let e = 10.0 * 0.0025 / 0.75 * (1.0 / r - r / 0.01);
        square += ((u - e) / 0.5).powi(2);
    }
    let rms = (square / f.liquid as f64).sqrt();
    println!("torque outer {outer:.3} inner {inner:.3}, velocity {rms:.4}");
    assert!((outer - 1.0).abs() < 0.12, "{outer}");
    assert!((inner - 1.0).abs() < 0.15, "{inner}");
    assert!(rms < 0.05, "{rms}");
}

/// The front of a collapsing water column (n² = 2) against Martin & Moyce
/// (1952), and the energy only falls.
#[test]
fn dam_break_against_martin_and_moyce() {
    let c = case(
        "water_column.toml",
        &[
            ("spacing = 0.001", "spacing = 0.002"),
            ("end = 0.6", "end = 0.25"),
        ],
    );
    let (k, _) = go(&c);
    let a: f64 = 0.05715;
    let measured = [
        (1.19, 1.44),
        (1.87, 2.33),
        (2.57, 3.22),
        (3.25, 4.11),
        (3.89, 5.00),
        (4.54, 5.89),
    ];
    for (t, z) in measured {
        let row = k
            .rows
            .iter()
            .find(|m| m.time * (2.0 * 9.81 / a).sqrt() >= t);
        let front = row.unwrap().upper[0] / a;
        println!("T = {t}: {front:.3}, measured {z}");
        // ahead of the measured front, as every solver without the removal
        // of the diaphragm and the friction of the dry floor
        assert!(front / z > 0.95 && front / z < 1.25, "{t}: {front} {z}");
    }
    let energy = |m: &Monitor| m.kinetic + m.potential;
    let start = energy(&k.rows[0]);
    let end = energy(k.rows.last().unwrap());
    println!("energy {:.4}", end / start);
    assert!(end < start * 1.003 && end > 0.95 * start);
}

/// The packed start follows round walls, which the lattice cuts in steps,
/// and keeps the density.
#[test]
fn packed_start_fits_round_walls() {
    let quality = |s: &str| {
        let c = case("rotating_cylinders.toml", &[("\"packed\"", s)]);
        fill::start(&c).unwrap().quality
    };
    let (packed, lattice) = (quality("\"packed\""), quality("\"lattice\""));
    println!("{packed:?}\n{lattice:?}");
    assert!(packed.density_rms < 0.015);
    assert!(packed.gradient_rms < 0.015);
    // 0.157 against 0.280: a second row of a staggered packing also lies
    // within one spacing of the wall, so the packed value is not 0
    assert!(packed.surface_rms < 0.6 * lattice.surface_rms);
}

/// The same bits for one and three threads.
#[test]
fn results_do_not_depend_on_the_threads() {
    let c = case(
        "water_column.toml",
        &[
            ("spacing = 0.001", "spacing = 0.003"),
            ("end = 0.6", "end = 0.1"),
        ],
    );
    let of = |n: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap();
        let (k, _) = pool.install(|| go(&c));
        (k.last.unwrap(), k.rows.last().unwrap().loads.clone())
    };
    let (a, b) = (of(1), of(3));
    assert_eq!(a.0.x, b.0.x);
    assert_eq!(a.0.v, b.0.v);
    assert_eq!(a.1, b.1);
}
