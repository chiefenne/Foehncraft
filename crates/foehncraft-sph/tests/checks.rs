use foehncraft_sph::Error;
use foehncraft_sph::case::{Backend, Case, Precision, StabilisationSpec, TurbulenceSpec, WallSpec};
use foehncraft_sph::fill;
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::{Frame, Monitor, Observer, Summary, resume, run};
use std::path::Path;

/// Keeps what a run reports.
#[derive(Default)]
pub struct Keep {
    pub rows: Vec<Monitor>,
    pub first: Option<Frame>,
    pub last: Option<Frame>,
}

impl Observer for Keep {
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
        self.rows.push(m.clone());
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        self.first.get_or_insert_with(|| f.clone());
        self.last = Some(f.clone());
        Ok(())
    }
}

pub fn case(file: &str, change: &[(&str, &str)]) -> Case {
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

/// Two fluids at rest in a closed tank stay at rest, each with its
/// hydrostatic pressure, and the surface between them stays flat: water under
/// air and under oil, with both stabilisations and both precisions.
#[test]
fn two_layers_stay_at_rest() {
    let air = "[fluids.air]\ndensity = 1.2\nviscosity = 1.8e-5\n";
    let oil = "[fluids.air]\ndensity = 900.0\nviscosity = 0.03\n";
    for (light, fluid, extra) in [
        (1.2, air, ""),
        (1.2, air, "stabilisation = \"delta\"\n"),
        (1.2, air, "precision = \"f64\"\n"),
        (900.0, oil, ""),
        (900.0, oil, "stabilisation = \"delta\"\n"),
    ] {
        let c = case(
            "two_layers.toml",
            &[
                ("spacing = 0.01\n", &format!("spacing = 0.01\n{extra}")),
                (air, fluid),
            ],
        );
        let (k, _) = go(&c);
        let f = k.last.unwrap();
        let g = 9.81;
        let bottom = g * 0.25 * (1000.0 + light);
        let exact = |y: f64| {
            if y > 0.25 {
                g * light * (0.5 - y)
            } else {
                g * (light * 0.25 + 1000.0 * (0.25 - y))
            }
        };
        let (mut square, mut high, mut low) = (0.0, 0.0f64, 1.0f64);
        for i in 0..f.liquid {
            square += ((f.p[i] - exact(f.x[i][1])) / bottom).powi(2);
            if f.fluid[i] == 0 {
                high = high.max(f.x[i][1]);
            } else {
                low = low.min(f.x[i][1]);
            }
        }
        let rms = (square / f.liquid as f64).sqrt();
        let b = k.rows.last().unwrap();
        let weight = b.loads[0].force[1] / -(g * 0.125 * (1000.0 + light));
        println!(
            "{light} {extra:?}: pressure {rms:.4}, speed {:.4}, weight {weight:.4}, water up to {high:.4}, the other down to {low:.4}",
            b.max_speed
        );
        // of the pressure at the bottom, of 2 √(g H) = 4.4 m/s, one spacing
        assert!(rms < 0.02, "{light} {extra}: {rms}");
        assert!(b.max_speed < 0.13, "{light} {extra}: {}", b.max_speed);
        assert!((weight - 1.0).abs() < 0.03, "{light} {extra}: {weight}");
        assert!(high < 0.26 && low > 0.24, "{light} {extra}: {high} {low}");
    }
}

/// The least pressure of the lighter fluid over the frames of a run.
#[derive(Default)]
struct Least(f64);

impl Observer for Least {
    fn monitor(&mut self, _: &Monitor) -> Result<(), Error> {
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        for i in (0..f.liquid).filter(|i| f.fluid[*i] == 1) {
            assert!(f.p[i].is_finite() && f.v[i].iter().all(|v| v.is_finite()));
            self.0 = self.0.min(f.p[i]);
        }
        Ok(())
    }
}

/// A gas bears no tension: a lid rises over the air of the two layers, the
/// air flows after it, and its pressure stays at 0 or above (with any
/// tension it falls to −1.9 Pa). With a `tension` of its own the air is
/// stretched as far as that.
#[test]
fn a_gas_bears_no_tension() {
    let lid = "[[wall]]\nname = \"lid\"\nshape = \"box\"\nlower = [0.0, 0.4, 0.0]\nupper = [0.5, 0.6, 0.0]\nvelocity = [0.0, 0.1, 0.0]\nramp = 0.05\n\n[time]";
    for tension in [None, Some(1.0)] {
        let key = tension.map_or(String::new(), |t| format!("tension = {t:?}\n"));
        let c = case(
            "two_layers.toml",
            &[
                (
                    "viscosity = 1.8e-5\n",
                    &format!("viscosity = 1.8e-5\n{key}"),
                ),
                ("[time]", lid),
                ("end = 2.0", "end = 0.325"),
                ("particles_every = 0.5", "particles_every = 0.025"),
            ],
        );
        let mut least = Least::default();
        let s = run(&c, &mut least).unwrap();
        println!(
            "tension {tension:?}: least pressure of the air {} Pa",
            least.0
        );
        assert_eq!(s.lost, 0);
        match tension {
            None => assert!(least.0 >= 0.0, "{}", least.0),
            Some(t) => assert!(least.0 < -0.5 * t && least.0 >= -1.001 * t, "{}", least.0),
        }
    }
}

/// The period of a swing about zero, rows of time and height: from its
/// first pass through zero to its last.
fn period_of(r: &[(f64, f64)]) -> f64 {
    let zeros: Vec<f64> = (1..r.len())
        .filter(|&k| r[k - 1].1 * r[k].1 < 0.0)
        .map(|k| r[k - 1].0 + (r[k].0 - r[k - 1].0) * r[k - 1].1 / (r[k - 1].1 - r[k].1))
        .collect();
    assert!(zeros.len() >= 4, "{zeros:?}");
    2.0 * (zeros[zeros.len() - 1] - zeros[0]) / (zeros.len() - 1) as f64
}

/// Keeps the height of the first mode of the water in a tank 1 m wide: a
/// surface 0.5 + a cos(π x) has its centre of mass at x = 0.5 − 4 a/π².
#[derive(Default)]
struct Mode {
    rows: Vec<(f64, f64)>,
    fastest: f64,
}

impl Observer for Mode {
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
        self.fastest = self.fastest.max(m.max_speed);
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        let (mut sum, mut n) = (0.0, 0);
        for i in 0..f.liquid {
            if f.fluid.get(i).is_none_or(|k| *k == 0) {
                sum += f.x[i][0];
                n += 1;
            }
        }
        let pi = std::f64::consts::PI;
        self.rows
            .push((f.time, pi * pi / 4.0 * (0.5 - sum / f64::from(n))));
        Ok(())
    }
}

impl Mode {
    /// The period from the passes through zero, and the height after the
    /// first period over that of the start.
    fn period_and_height(&self) -> (f64, f64) {
        let r = &self.rows;
        let period = period_of(r);
        let after = r
            .iter()
            .filter(|(t, _)| (t - period).abs() < 0.25 * period)
            .map(|(_, a)| *a)
            .fold(0.0, f64::max);
        (period, after / r[0].1)
    }
}

/// Water sloshes under a gas as particles: the period of the first mode
/// against that of the linear theory of two fluids, with a gas a fifth as
/// heavy as the water and with air. Under air the wave keeps 85 % of its
/// height over a period. Under the heavy gas only the period is checked:
/// there the wave loses 28 %, a limit of the method that step 40 states
/// (maintainer's choice of 2026-12-25; its cure is stage S11, the test
/// `sloshing_under_a_heavy_gas_keeps_its_height`).
#[test]
fn sloshing_under_a_gas_keeps_the_period() {
    let (g, k) = (9.81, std::f64::consts::PI);
    for (light, name) in [(200.0, "a heavy gas"), (1.2, "air")] {
        let c = case(
            "sloshing_two_fluids.toml",
            &[("density = 1.2", &format!("density = {light:?}"))],
        );
        let mut m = Mode::default();
        let s = run(&c, &mut m).unwrap();
        assert_eq!(s.lost, 0);
        let w2: f64 = g * k * (1000.0 - light) / ((1000.0 + light) / (0.5 * k).tanh());
        let exact = 2.0 * std::f64::consts::PI / w2.sqrt();
        let (period, height) = m.period_and_height();
        println!(
            "{name}: period {period:.4} s, exact {exact:.4} s ({:+.2} %), height after a period {height:.3}, fastest {:.3} m/s",
            100.0 * (period / exact - 1.0),
            m.fastest
        );
        assert!((m.rows[0].1 - 0.03).abs() < 1e-3, "{}", m.rows[0].1);
        assert!((period / exact - 1.0).abs() < 0.03, "{name}: {period}");
        assert!(height < 1.02, "{name}: {height}");
        if light < 100.0 {
            assert!(height > 0.85, "{name}: {height}");
        }
    }
}

/// Water sloshes under a gas a fifth as heavy and keeps its wave (stage
/// S11): over a reference density, which counts the pressure from the weight
/// of the gas, and from a start without the rows of the lattice
/// (`sloshing_heavy_gas.toml`) the first mode keeps 85 % of its height over
/// a period, with the period of the linear theory. Without both it keeps
/// 72 %. With the reference density alone it keeps 84 %: the steady loss is
/// halved, and what is left is the loss of the first half period of a start
/// on the lattice; that part is held above 80 % here.
#[test]
fn sloshing_under_a_heavy_gas_keeps_its_height() {
    let (g, k, light) = (9.81, std::f64::consts::PI, 200.0);
    let w2: f64 = g * k * (1000.0 - light) / ((1000.0 + light) / (0.5 * k).tanh());
    let exact = 2.0 * std::f64::consts::PI / w2.sqrt();
    for (name, start, least) in [
        (
            "reference density, shaken start",
            "start = \"shaken\"\n",
            0.85,
        ),
        ("reference density alone", "", 0.80),
    ] {
        let c = case(
            "sloshing_heavy_gas.toml",
            &[("start = \"shaken\"\n", start)],
        );
        assert_eq!(c.sph.reference_density, light);
        let mut m = Mode::default();
        let s = run(&c, &mut m).unwrap();
        assert_eq!(s.lost, 0);
        let (period, height) = m.period_and_height();
        println!(
            "{name}: period {period:.4} s, exact {exact:.4} s ({:+.2} %), height after a period {height:.3}, fastest {:.3} m/s",
            100.0 * (period / exact - 1.0),
            m.fastest
        );
        assert!((m.rows[0].1 - 0.03).abs() < 1e-3, "{}", m.rows[0].1);
        assert!((period / exact - 1.0).abs() < 0.03, "{name}: {period}");
        assert!(height > least && height < 1.02, "{name}: {height}");
    }
}

/// Fluids at rest in a full tank over a reference density: the particle
/// files hold the whole pressure, that of the weight above and the start
/// pressure of the tank, the tank carries the whole weight although the
/// particles feel only theirs less that of the reference, and the surface
/// between two fluids stays in place. Water under oil over the density of
/// the oil, from the lattice and from a shaken start; water under air over
/// that of the air; one liquid over its own density, which then has no
/// weight at all, and over half of it.
#[test]
fn layers_rest_over_a_reference_density() {
    let air = "[fluids.air]\ndensity = 1.2\nviscosity = 1.8e-5\n";
    let oil = "[fluids.air]\ndensity = 900.0\nviscosity = 0.03\n";
    let none = "";
    let named = "fluid = \"air\"\n";
    let shaken = "start = \"shaken\"\n";
    for (light, fluid, reference, pressure, extra) in [
        (900.0, oil, 900.0, 100.0, ""),
        (900.0, oil, 900.0, 100.0, shaken),
        (1.2, air, 1.2, 0.0, ""),
        (1000.0, none, 1000.0, 100.0, ""),
        (1000.0, none, 500.0, 100.0, shaken),
    ] {
        let c = case(
            "two_layers.toml",
            &[
                (
                    "spacing = 0.01\n",
                    &format!("spacing = 0.01\nreference_density = {reference:?}\n{extra}"),
                ),
                (
                    "viscosity = 1.0e-3\n",
                    &format!("viscosity = 1.0e-3\npressure = {pressure:?}\n"),
                ),
                (air, fluid),
                (named, if fluid.is_empty() { "" } else { named }),
            ],
        );
        assert_eq!(c.fluids.is_empty(), fluid.is_empty());
        let (k, _) = go(&c);
        let f = k.last.unwrap();
        let g = 9.81;
        let bottom = g * 0.25 * (1000.0 + light);
        let exact = |y: f64| {
            pressure
                + if y > 0.25 {
                    g * light * (0.5 - y)
                } else {
                    g * (light * 0.25 + 1000.0 * (0.25 - y))
                }
        };
        let (mut square, mut high, mut low) = (0.0, 0.0f64, 1.0f64);
        for i in 0..f.liquid {
            square += ((f.p[i] - exact(f.x[i][1])) / bottom).powi(2);
            match f.fluid.get(i) {
                Some(0) => high = high.max(f.x[i][1]),
                Some(_) => low = low.min(f.x[i][1]),
                None => (high, low) = (0.25, 0.25),
            }
        }
        let rms = (square / f.liquid as f64).sqrt();
        let b = k.rows.last().unwrap();
        let weight = b.loads[0].force[1] / -(g * 0.125 * (1000.0 + light));
        println!(
            "{light} over {reference} {extra:?}: pressure {rms:.5}, speed {:.4}, weight {weight:.4}, water up to {high:.4}, the other down to {low:.4}",
            b.max_speed
        );
        // of the pressure at the bottom, of 2 √(g H) = 4.4 m/s, one spacing:
        // the bands of the layers without a reference density
        assert!(rms < 0.02, "{light} {extra}: {rms}");
        assert!(b.max_speed < 0.13, "{light} {extra}: {}", b.max_speed);
        assert!((weight - 1.0).abs() < 0.03, "{light} {extra}: {weight}");
        assert!(high < 0.26 && low > 0.24, "{light} {extra}: {high} {low}");
    }
}

/// A reference density is for a container full of fluids: a free surface, a
/// lightest fluid that bears tension without a start pressure, a surface
/// tension and a density above that of the lightest fluid are refused, each
/// with what to give instead.
#[test]
fn a_reference_density_needs_a_full_container() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/sph");
    let read = |file: &str, change: &[(&str, &str)]| {
        let mut text = std::fs::read_to_string(dir.join(file))
            .unwrap()
            .replace("\r\n", "\n");
        for (a, b) in change {
            assert!(text.contains(a), "{file}: no `{a}`");
            text = text.replacen(a, b, 1);
        }
        Case::from_toml(&text, &dir)
    };
    let spacing = "spacing = 0.01\n";
    let viscosity = "viscosity = 1.0e-3\n";
    let air = "[fluids.air]\ndensity = 1.2\nviscosity = 1.8e-5\n";
    let oil = "[fluids.air]\ndensity = 900.0\nviscosity = 0.03\n";
    let over = |density: f64| format!("{spacing}reference_density = {density:?}\n");
    // oil at the reference density has no weight that keeps it under pressure
    let e = read("two_layers.toml", &[(spacing, &over(900.0)), (air, oil)]).unwrap_err();
    assert!(e.message.contains("fluid.pressure"), "{e:?}");
    // (air bears no tension, and an oil that is told so neither)
    read("two_layers.toml", &[(spacing, &over(1.2))]).unwrap();
    let slack = format!("{oil}tension = 0.0\n");
    read("two_layers.toml", &[(spacing, &over(900.0)), (air, &slack)]).unwrap();
    // heavier than the lightest fluid
    let e = read("two_layers.toml", &[(spacing, &over(1.3))]).unwrap_err();
    assert!(e.message.contains("lightest"), "{e:?}");
    // a surface tension needs a free surface
    let tense = format!("{viscosity}pressure = 100.0\nsurface_tension = 0.072\n");
    let none = "# a further fluid: every fill names the fluid it holds\n[fluids.air]\ndensity = 1.2\nviscosity = 1.8e-5\n";
    let e = read(
        "two_layers.toml",
        &[
            (spacing, &over(1000.0)),
            (viscosity, &tense),
            (none, ""),
            ("fluid = \"air\"\n", ""),
        ],
    )
    .unwrap_err();
    assert!(e.message.contains("surface_tension"), "{e:?}");
    // water with a free surface: the case reads, the start refuses it
    let pressed = format!("{viscosity}pressure = 100.0\n");
    let c = read(
        "still_water.toml",
        &[
            (
                "spacing = 0.02\n",
                "spacing = 0.02\nreference_density = 1000.0\n",
            ),
            (viscosity, &pressed),
        ],
    )
    .unwrap();
    let e = run(&c, &mut Keep::default()).unwrap_err();
    assert!(e.message.contains("free surface"), "{e}");
}

/// A shaken start leaves the rows of the lattice, keeps the density of the
/// packed start, and is the same in every run.
#[test]
fn a_shaken_start_has_no_rows() {
    let start = |s: &str| {
        // (with its line end: the head of the file names the key too)
        let c = case("sloshing_heavy_gas.toml", &[("start = \"shaken\"\n", s)]);
        fill::start(&c).unwrap()
    };
    // the share of the particles within a hundredth of a spacing of a row
    let rows = |x: &[[f64; 3]]| {
        let on = x
            .iter()
            .filter(|p| {
                let r = p[1] / 0.01 - 0.5;
                (r - r.round()).abs() < 0.01
            })
            .count();
        on as f64 / x.len() as f64
    };
    let shaken = "start = \"shaken\"\n";
    let (shaken, again, lattice) = (start(shaken), start(shaken), start(""));
    println!(
        "{:?}\n{:?}\non rows: {:.3} and {:.3}",
        shaken.quality,
        lattice.quality,
        rows(&shaken.x),
        rows(&lattice.x)
    );
    assert_eq!(shaken.x, again.x);
    assert_eq!(shaken.fluid, again.fluid);
    assert_eq!(shaken.x.len(), lattice.x.len());
    assert!(rows(&lattice.x) > 0.99);
    assert!(rows(&shaken.x) < 0.3);
    assert!(shaken.quality.density_rms < 0.015);
    assert!(shaken.quality.gradient_rms < 0.03);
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
    assert!((outer - 1.0).abs() < 0.05, "{outer}");
    assert!((inner - 1.0).abs() < 0.05, "{inner}");
    assert!(rms < 0.005, "{rms}");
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

/// A closed drum full of liquid that turns like a solid.
fn full_drum() -> Case {
    let text = "case_format = \"sph-0.1\"
[sph]
dimension = 2
spacing = 0.005
start = \"packed\"
max_speed = 1.0
[fluid]
density = 1000.0
pressure = 500.0
[[fill]]
shape = \"cylinder\"
center = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
radius = 0.1
omega = [0.0, 0.0, 10.0]
[[wall]]
name = \"drum\"
shape = \"cylinder\"
solid = \"outside\"
center = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
radius = 0.1
[time]
end = 0.6283
";
    Case::from_toml(text, Path::new(".")).unwrap()
}

/// A surface file without `scale` is in millimetres; in a case of the first
/// format it is in metres (D589). `stl` is the older name of the shape.
#[test]
fn the_unit_of_a_surface_follows_the_case_format() {
    let text = |format: &str, shape: &str| {
        format!(
            "case_format = \"{format}\"\n[sph]\ndimension = 3\nspacing = 0.005\nmax_speed = 1.0\n\
             [fluid]\ndensity = 1000.0\n[[fill]]\nshape = \"{shape}\"\nfile = \"body.stl\"\n\
             [time]\nend = 0.1\n"
        )
    };
    let scale =
        |format: &str, shape: &str| match Case::from_toml(&text(format, shape), Path::new("."))
            .unwrap()
            .fill
            .remove(0)
            .shape
        {
            foehncraft_sph::shape::ShapeSpec::Surface { scale, .. } => scale,
            other => panic!("{other:?}"),
        };
    assert_eq!(scale("sph-0.1", "stl"), Some(1.0));
    assert_eq!(scale("sph-0.2", "stl"), None);
    assert_eq!(scale("sph-0.2", "surface"), None);
}

/// A run that stops and goes on from its restart file has the bits of a run
/// that does not stop, on the CPU and with the GPU kernels, with walls that
/// turn, with two fluids and over a reference density; the file goes through
/// the disk.
#[test]
fn a_restart_keeps_the_bits() {
    struct K(Keep, Vec<Checkpoint>);
    impl Observer for K {
        fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
            self.0.monitor(m)
        }
        fn frame(&mut self, f: &Frame) -> Result<(), Error> {
            self.0.frame(f)
        }
        fn checkpoint(&mut self, k: &Checkpoint) -> Result<(), Error> {
            self.1.push(k.clone());
            Ok(())
        }
    }
    let file = std::env::temp_dir().join(format!("sph-restart-{}.sph", std::process::id()));
    let fine = "\n[[refine]]\nwall = \"hub\"\nspacing = 0.001\ndistance = 0.005\n";
    for (backend, more) in [
        (Backend::Cpu, ""),
        (Backend::CpuKernels, ""),
        (Backend::Cpu, fine),
        (Backend::CpuKernels, fine),
        (Backend::Cpu, "full"),
        (Backend::CpuKernels, "full"),
        (Backend::Cpu, "fluids"),
        (Backend::CpuKernels, "fluids"),
        (Backend::Cpu, "reference"),
        (Backend::CpuKernels, "reference"),
    ] {
        let time = "\n[time]\n";
        let mut c = if more == "full" {
            full_drum()
        } else if more == "fluids" {
            // (the fluid of a particle and its mass go through the file)
            case(
                "sloshing_two_fluids.toml",
                &[("spacing = 0.01", "spacing = 0.02")],
            )
        } else if more == "reference" {
            // (the reference density too)
            case(
                "sloshing_heavy_gas.toml",
                &[("spacing = 0.01", "spacing = 0.02")],
            )
        } else {
            case("drum_with_bars.toml", &[(time, &format!("{more}{time}"))])
        };
        c.time.end = 0.02;
        c.output.restart_every = 0.007;
        c.output.particles_every = 0.0;
        c.run.backend = backend;
        let mut a = K(Keep::default(), Vec::new());
        let sa = run(&c, &mut a).unwrap();
        assert_eq!(a.1.len(), 3);
        for k in &a.1[..2] {
            // (between two lists)
            assert!(k.head.listed_at < k.head.time, "{:?}", k.head);
            k.write(&file).unwrap();
            let k = Checkpoint::read(&file).unwrap();
            let mut b = K(Keep::default(), Vec::new());
            let sb = resume(&c, Some(k), &mut b).unwrap();
            let same = (sa.steps, sa.lists) == (sb.steps, sb.lists);
            assert!(same, "{backend:?} {more}: {sa:?} {sb:?}");
            assert_eq!(a.1.last(), b.1.last(), "{backend:?}");
            let (ma, mb) = (a.0.rows.last().unwrap(), b.0.rows.last().unwrap());
            assert_eq!(ma.loads, mb.loads);
        }
        // another case is refused, a file cut off too
        if more == "reference" {
            c.sph.reference_density = 100.0;
            let e = resume(&c, Some(a.1[0].clone()), &mut Keep::default()).unwrap_err();
            assert!(e.message.contains("reference density"), "{e}");
            c.sph.reference_density = 200.0;
        }
        c.sph.max_speed = Some(3.0);
        let e = resume(&c, Some(a.1[0].clone()), &mut Keep::default()).unwrap_err();
        assert!(e.message.contains("speed of sound"), "{e}");
        let bytes = std::fs::read(&file).unwrap();
        std::fs::write(&file, &bytes[..bytes.len() - 1]).unwrap();
        assert_eq!(Checkpoint::read(&file).unwrap_err().code, "SPH006");
    }
    let _ = std::fs::remove_file(&file);
}

/// Fine particles in a corner of the tank of `still_water.toml`.
const FINE_CORNER: &str = "
[[refine]]
shape = \"box\"
lower = [0.0, 0.0, 0.0]
upper = [0.3, 0.2, 0.0]
spacing = 0.012
";

/// Far from a zone the walls keep the coarse spacing, however fast the
/// spacing grows from the zone (a growth above 0.1 once halved the spacing of
/// every wall).
#[test]
fn walls_far_from_a_zone_stay_coarse() {
    let time = "\n[time]\n";
    let count = |growth: f64| {
        let c = case(
            "still_water.toml",
            &[
                (
                    "spacing = 0.02",
                    &format!("spacing = 0.04\ngrowth = {growth}"),
                ),
                (time, &format!("{FINE_CORNER}{time}")),
            ],
        );
        let s = fill::start(&c).unwrap();
        (s.x.len(), s.walls.len())
    };
    let (slow, fast) = (count(0.1), count(0.4));
    println!("growth 0.1: {slow:?}, growth 0.4: {fast:?}");
    // a faster growth leaves fewer fine particles, of the liquid and of the walls
    assert!(fast.0 < slow.0 && fast.1 < slow.1, "{slow:?} {fast:?}");
    assert!(fast.1 > slow.1 / 2, "{slow:?} {fast:?}");
}

/// Water at rest with a fine corner: particles split and merge, the mass
/// stays, the floor carries the weight and the pressure is hydrostatic.
#[test]
fn still_water_with_fine_particles_in_a_corner() {
    let time = "\n[time]\n";
    let c = case(
        "still_water.toml",
        &[
            ("spacing = 0.02", "spacing = 0.04"),
            ("upper = [1.0, 0.5, 0.0]", "upper = [1.0, 0.48, 0.0]"),
            (time, &format!("{FINE_CORNER}{time}")),
        ],
    );
    let (k, s) = go(&c);
    let f = k.last.unwrap();
    let volume: f64 = f.volume[..f.liquid].iter().sum();
    let late: Vec<&Monitor> = k.rows.iter().filter(|m| m.time > 0.3).collect();
    let weight = late.iter().map(|m| m.loads[0].force[1]).sum::<f64>()
        / late.len() as f64
        / -(9810.0 * 0.48);
    let square: f64 = (0..f.liquid)
        .map(|i| ((f.p[i] - 9810.0 * (0.48 - f.x[i][1])) / 4709.0).powi(2))
        .sum();
    let rms = (square / f.liquid as f64).sqrt();
    let speed = k.rows.last().unwrap().max_speed;
    println!("{s:?}\nweight {weight:.4}, pressure {rms:.4}, speed {speed:.3}");
    assert!(s.split > 20 && s.merged > 20, "{s:?}");
    assert!((volume - 0.48).abs() < 1e-12, "{volume}");
    assert!((weight - 1.0).abs() < 0.01, "{weight}");
    assert!(rms < 0.03, "{rms}");
    assert!(speed < 0.25, "{speed}");
    // 25 x 12 particles of the coarse size, about 420 in the fine corner
    let small = |v: &&f64| **v < 0.02 * 0.02;
    let fine = f.volume[..f.liquid].iter().filter(small).count();
    assert!(fine > 350, "{fine}");
}

/// The GPU kernels, run on the CPU threads, give the run of the CPU solver:
/// the same order of the particles after many lists and the same numbers to
/// rounding. The drum has walls that turn and are sorted again, the 3D case
/// lists and a viscous stress in three dimensions, the water column the
/// other stabilisation, the disc the wall function of a turning wall under
/// a turning liquid, the sloshing under a gas the pairs of two fluids, the
/// drop on a wall in air the surface tension between them.
#[test]
fn gpu_kernels_agree_with_the_cpu_solver() {
    for (file, end, spacing) in [
        ("still_water.toml", 0.3, Some(0.04)),
        ("drum_with_bars.toml", 0.05, None),
        ("column_on_block.toml", 0.1, Some(0.05)),
        ("column_on_block.toml", 0.11, Some(0.05)),
        ("water_column.toml", 0.12, Some(0.004)),
        ("disc_in_housing.toml", 0.01, Some(0.0125)),
        ("sloshing_two_fluids.toml", 0.4, Some(0.02)),
        ("sloshing_heavy_gas.toml", 0.4, Some(0.02)),
        ("drop_on_wall.toml", 0.004, None),
        ("drop_swings_3d.toml", 0.01, Some(0.0002)),
        // (shorter: after 2 ms the roughness of the surface with the air
        // makes rounding differences grow tenfold in every 0.1 ms)
        ("drop_on_wall_in_air.toml", 0.002, None),
        ("full", 0.1, None),
    ] {
        let time = "\n[time]\n";
        let sizes = file.starts_with("still");
        let more = if sizes { FINE_CORNER } else { "" };
        let mut c = if file == "full" {
            full_drum()
        } else {
            case(file, &[(time, &format!("{more}{time}"))])
        };
        c.time.end = end;
        if let Some(dx) = spacing {
            c.sph.spacing = dx;
        }
        if file.starts_with("column") {
            c.sph.walls = WallSpec::NoSlip;
            c.fluid.viscosity = 1.0;
            if end > 0.1 {
                c.sph.walls = WallSpec::WallFunction;
                c.sph.turbulence = TurbulenceSpec::Sigma;
                c.fluid.viscosity = 0.001;
            }
        }
        if file.starts_with("drum") {
            c.fluid.tension = Some(20.0);
        }
        if file.starts_with("water") {
            c.sph.stabilisation = StabilisationSpec::Delta;
        }
        assert_eq!(
            file.contains("sloshing") || file.contains("in_air"),
            !c.fluids.is_empty()
        );
        assert_eq!(file.contains("heavy"), c.sph.reference_density > 0.0);
        c.sph.precision = Precision::F64;
        c.output.particles_every = 0.0;
        let (a, sa) = go(&c);
        c.run.backend = Backend::CpuKernels;
        let (b, sb) = go(&c);
        assert_eq!(
            (sa.steps, sa.lists, sa.lost),
            (sb.steps, sb.lists, sb.lost),
            "{file}"
        );
        assert!(sa.lists > 5, "{file}: {} lists", sa.lists);
        assert_eq!((sa.split, sa.merged), (sb.split, sb.merged), "{file}");
        assert!(!sizes || sa.split > 5 && sa.merged > 5, "{file}: {sa:?}");
        assert!((sa.neighbours - sb.neighbours).abs() < 1e-9, "{file}");
        let (fa, fb) = (a.last.unwrap(), b.last.unwrap());
        // (rounding decides about new particles right on the edge of a cell)
        let order = |f: &Frame| {
            let mut o: Vec<usize> = (0..f.x.len()).collect();
            if sizes {
                o[..f.liquid].sort_by_key(|&i| f.id[i]);
            }
            o
        };
        let (oa, ob) = (order(&fa), order(&fb));
        if let Some(t) = c.fluid.tension {
            let least = fa.p.iter().copied().fold(0.0, f64::min);
            assert!((least + t).abs() < 1e-3 * t, "tension {least}");
        }
        let mut far = 0.0_f64;
        for (&i, &j) in oa.iter().zip(&ob) {
            assert_eq!(fa.id[i], fb.id[j], "{file}: another order");
            assert_eq!(fa.surface[i], fb.surface[j], "{file}");
            assert_eq!(fa.wall[i], fb.wall[j], "{file}");
            assert_eq!(fa.fluid.get(i), fb.fluid.get(j), "{file}");
            let (p, q) = (fa.x[i], fb.x[j]);
            (0..3).for_each(|d| far = far.max((p[d] - q[d]).abs()));
        }
        assert!(
            far < 1e-7 * c.sph.spacing,
            "{file}: positions differ by {far:e}"
        );
        let (ma, mb) = (a.rows.last().unwrap(), b.rows.last().unwrap());
        assert!(
            (ma.kinetic - mb.kinetic).abs() < 1e-8 * (ma.kinetic + 1e-9),
            "{file}"
        );
        // (the first row sums its loads before any step; in the full drum
        // they are the rounding of pressures that cancel, hence its floor)
        let first = a.rows[0].loads.iter().zip(&b.rows[0].loads);
        let last = ma.loads.iter().zip(&mb.loads);
        for ((p, q), floor) in first.map(|l| (l, 1e-5)).chain(last.map(|l| (l, 1e-6))) {
            let size = p
                .force
                .iter()
                .chain(&p.torque)
                .fold(floor, |m: f64, v| m.max(v.abs()));
            for d in 0..3 {
                assert!(
                    (p.force[d] - q.force[d]).abs() < 1e-7 * size,
                    "{file}: {p:?} {q:?}"
                );
                assert!(
                    (p.torque[d] - q.torque[d]).abs() < 1e-7 * size,
                    "{file}: {p:?} {q:?}"
                );
            }
        }
    }
}

/// A disc turns in a housing under oil that turns at 0.313 of its rate, with
/// boundary layers a fifth of a particle thick (Re = 10⁵): the wall function
/// gives the torque of the exact similarity solution for the swirl that the
/// oil has in the run (−G′(0)/(1 − K) = 0.7632 at K = 0.313 and 0.7978 at
/// 0.4), and the oil keeps its swirl.
#[test]
fn a_turning_disc_has_the_torque_of_its_layer() {
    let c = case(
        "disc_in_housing.toml",
        &[
            ("viscosity = 1.0e-3", "viscosity = 1.0e-2"),
            ("omega = [0.0, 0.0, 40.0]", "omega = [0.0, 0.0, 31.3]"),
            ("end = 0.15", "end = 0.04"),
        ],
    );
    let (k, _) = go(&c);
    let (a, omega, gap, dx) = (0.1_f64, 100.0_f64, 0.025, c.sph.spacing);
    let late: Vec<&Monitor> = k.rows.iter().filter(|m| m.time > 0.015).collect();
    // (the loads in the order of the case: housing, rotor)
    let mean =
        |w: usize| late.iter().map(|m| m.loads[w].torque[2]).sum::<f64>() / late.len() as f64;
    // the oil away from the walls
    let f = k.last.unwrap();
    let (mut spin, mut inertia) = (0.0, 0.0);
    for i in 0..f.liquid {
        let (x, v) = (f.x[i], f.v[i]);
        let r2 = x[0] * x[0] + x[1] * x[1];
        if x[2] > dx && x[2] < gap - dx && r2 > 0.09 * a * a && r2 < 0.81 * a * a {
            spin += x[0] * v[1] - x[1] * v[0];
            inertia += r2;
        }
    }
    let swirl = spin / inertia / omega;
    let slope = 0.7632 + (swirl - 0.313) * (0.7978 - 0.7632) / (0.4 - 0.313);
    let reynolds = 1000.0 * omega * a * a / c.fluid.viscosity;
    // of one side: C_m/2 · ρ ω² a⁵/2 with C_m = 2π (1 − K) slope/√Re
    let exact = 0.5 * std::f64::consts::PI * (1.0 - swirl) * slope / reynolds.sqrt()
        * 1000.0
        * omega
        * omega
        * a.powi(5);
    let (disc, housing) = (-mean(1) / exact, mean(0) / exact);
    println!(
        "swirl {swirl:.3}, torque of the disc {disc:.3} and of the housing {housing:.3} of the exact"
    );
    assert!((swirl - 0.32).abs() < 0.03, "{swirl}");
    assert!((disc - 1.0).abs() < 0.05, "{disc}");
    // the housing does not carry it all yet: the oil still spins up
    assert!(housing > 0.4 && housing < 1.0, "{housing}");
}

/// A liquid that turns in a round container without friction keeps turning:
/// the wall is smooth, whatever lattice its particles make, and the reported
/// torque is what the liquid has lost.
#[test]
fn a_smooth_wall_does_not_brake() {
    for (shifting, loss) in [(false, 0.005), (true, 0.05)] {
        let mut c = full_drum();
        c.sph.shifting = shifting;
        c.time.end = 0.6283;
        let mut k = Keep::default();
        run(&c, &mut k).unwrap();
        let spin = |f: &Frame| {
            let of = |(x, v): (&[f64; 3], &[f64; 3])| x[0] * v[1] - x[1] * v[0];
            1000.0 * 2.5e-5 * f.x.iter().zip(&f.v).take(f.liquid).map(of).sum::<f64>()
        };
        let (first, last) = (
            spin(k.first.as_ref().unwrap()),
            spin(k.last.as_ref().unwrap()),
        );
        let torque: f64 = k
            .rows
            .windows(2)
            .map(|w| (w[1].time - w[0].time) * w[1].loads[0].torque[2])
            .sum();
        assert!((last / first - 1.0).abs() < loss, "{first} {last}");
        // (the shifting moves spin without a force)
        assert!(torque.abs() < 0.005 * first, "{torque} of {first}");
    }
}

/// Water at rest around a block: the sharp edges push nothing, and the block
/// has its lift.
#[test]
fn still_water_stays_at_rest_beside_sharp_edges() {
    let text = "case_format = \"sph-0.1\"
[sph]
dimension = 2
spacing = 0.005
gravity = [0.0, -9.81, 0.0]
max_speed = 1.0
[fluid]
density = 1000.0
viscosity = 1.0e-3
[[fill]]
shape = \"box\"
lower = [0.0, 0.0, 0.0]
upper = [0.3, 0.2, 0.0]
[[wall]]
name = \"tank\"
shape = \"box\"
solid = \"outside\"
lower = [0.0, 0.0, 0.0]
upper = [0.3, 0.4, 0.0]
[[wall]]
name = \"body\"
shape = \"box\"
lower = [0.13, 0.1, 0.0]
upper = [0.17, 0.14, 0.0]
[time]
end = 1.0
[output]
monitor_every = 0.02
";
    let c = Case::from_toml(text, Path::new(".")).unwrap();
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    let rows = &k.rows[5..];
    let mean = |f: &dyn Fn(&Monitor) -> f64| rows.iter().map(f).sum::<f64>() / rows.len() as f64;
    let lift = mean(&|m| m.loads[1].force[1]) / (1000.0 * 9.81 * 0.04 * 0.04);
    let speed = (2.0 * mean(&|m| m.kinetic) / (1000.0 * 0.0584)).sqrt();
    println!("lift {lift}, speed {speed}");
    assert!((lift - 1.0).abs() < 0.03, "{lift}");
    assert!(speed < 0.01, "{speed} m/s (rms)");
}

/// Keeps the shape of a drop about its centre, the mean of x² less that of
/// y² over its particles (of y² and z² in 3D), and the mean pressure within
/// 0.6 mm of the centre.
#[derive(Default)]
struct Drop {
    shape: Vec<(f64, f64)>,
    inside: Vec<(f64, f64)>,
    fastest: f64,
}

impl Observer for Drop {
    fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
        self.fastest = m.max_speed;
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        let n = f.liquid as f64;
        let x = &f.x[..f.liquid];
        let c = [0, 1, 2].map(|d| x.iter().map(|x| x[d]).sum::<f64>() / n);
        let q = [0, 1, 2].map(|d| x.iter().map(|x| (x[d] - c[d]).powi(2)).sum::<f64>() / n);
        let across = if q[2] > 0.0 {
            0.5 * (q[1] + q[2])
        } else {
            q[1]
        };
        self.shape.push((f.time, q[0] - across));
        let (mut p, mut k) = (0.0, 0);
        for (i, x) in x.iter().enumerate() {
            if (0..3).map(|d| (x[d] - c[d]).powi(2)).sum::<f64>() < 0.6e-3 * 0.6e-3 {
                p += f.p[i];
                k += 1;
            }
        }
        self.inside.push((f.time, p / f64::from(k)));
        Ok(())
    }
}

/// A drop of water of 1 mm radius in no gravity (a disc with 20 particles
/// over the radius, a ball with 10): at rest it has the pressure of its
/// surface tension inside, γ/R = 72 Pa and 2 γ/R = 144 Pa, and stays at
/// rest but for stray speeds a tenth of √(γ/(ρ R)) in 2D and a fifth in 3D.
/// Stretched at the start, it swings with the period of Rayleigh (1879),
/// ω² = 6 γ/(ρ R³) and 8 γ/(ρ R³): the surface force acts in a layer under
/// the surface, as if the drop were half a spacing larger, which makes the
/// period 4 % long with 20 particles over the radius and 6 % with 10; with
/// 40 it is within 1 % (`tools/check/sph_tension.py`).
#[test]
fn a_drop_has_the_pressure_and_the_period_of_its_surface_tension() {
    let pi = std::f64::consts::PI;
    for (file, dim, coarse) in [
        ("drop_swings.toml", 2, Some(("2.5e-5", "5.0e-5"))),
        ("drop_swings_3d.toml", 3, None),
    ] {
        let size = coarse.map(|(a, b)| (format!("spacing = {a}"), format!("spacing = {b}")));
        let mut change: Vec<(&str, &str)> = size.iter().map(|(a, b)| (&a[..], &b[..])).collect();
        let stretch = if dim == 2 {
            "stretch = [33.0, -33.0, 0.0]"
        } else {
            "stretch = [40.0, -20.0, -20.0]"
        };
        let c = case(file, &change);
        let (gamma, rho, dx) = (c.fluid.surface_tension, c.fluid.density, c.sph.spacing);
        let mut d = Drop::default();
        let s = run(&c, &mut d).unwrap();
        assert_eq!(s.lost, 0);
        // the radius of the liquid that the particles are
        let n = s.particles as f64;
        let (radius, exact) = if dim == 2 {
            let r = (n * dx * dx / pi).sqrt();
            (r, 2.0 * pi / (6.0 * gamma / (rho * r.powi(3))).sqrt())
        } else {
            let r = (0.75 * n * dx.powi(3) / pi).cbrt();
            (r, 2.0 * pi / (8.0 * gamma / (rho * r.powi(3))).sqrt())
        };
        let period = period_of(&d.shape);
        println!(
            "{dim}D, {n} particles, radius {radius:.3e}: period {period:.3e} s, exact {exact:.3e} s ({:+.2} %)",
            100.0 * (period / exact - 1.0)
        );
        assert!((radius / 1e-3 - 1.0).abs() < 0.01, "{dim}D: {radius}");
        let long = period / exact - 1.0;
        let band = if dim == 2 { 0.0..0.06 } else { 0.0..0.09 };
        assert!(band.contains(&long), "{dim}D: period {period}");

        change.push((stretch, "stretch = [0.0, 0.0, 0.0]"));
        change.push(if dim == 2 {
            ("end = 0.02", "end = 0.01")
        } else {
            ("end = 0.017", "end = 0.01")
        });
        let c = case(file, &change);
        let mut d = Drop::default();
        let s = run(&c, &mut d).unwrap();
        assert_eq!(s.lost, 0);
        let exact = f64::from(dim - 1) * gamma / radius;
        let late: Vec<f64> = d
            .inside
            .iter()
            .filter(|(t, _)| *t > 0.005)
            .map(|(_, p)| *p)
            .collect();
        let p = late.iter().sum::<f64>() / late.len() as f64;
        let stray = d.fastest / (gamma / (rho * radius)).sqrt();
        println!(
            "{dim}D at rest: {p:.2} Pa inside, exact {exact:.2} Pa ({:+.2} %), fastest particle {stray:.3} of the capillary speed",
            100.0 * (p / exact - 1.0)
        );
        assert!(
            (p / exact - 1.0).abs() < if dim == 2 { 0.04 } else { 0.05 },
            "{dim}D: {p} Pa"
        );
        assert!(stray < if dim == 2 { 0.1 } else { 0.2 }, "{dim}D: {stray}");
    }
}

/// A drop of water at rest in air, both as particles, 10 over the radius:
/// the pressure in it over that of the air is about s/R (in the check of
/// stage S12 with 20 and 40 over the radius), and the drop stays in its
/// place (within half a spacing of these coarse particles).
#[test]
fn a_drop_in_air_has_the_pressure_of_its_surface_tension() {
    let mut c = case(
        "drop_in_air.toml",
        &[("spacing = 5.0e-5", "spacing = 1.0e-4")],
    );
    c.time.end = 6.0e-3;
    c.output.particles_every = 0.0;
    let (k, _) = go(&c);
    let f = k.last.unwrap();
    let water: Vec<usize> = (0..f.liquid).filter(|&i| f.fluid[i] == 0).collect();
    let middle = [0, 1].map(|d| water.iter().map(|&i| f.x[i][d]).sum::<f64>() / water.len() as f64);
    assert!(middle[0].hypot(middle[1]) < 0.5e-4, "{middle:?}");
    let far = |i: usize| (f.x[i][0] - middle[0]).hypot(f.x[i][1] - middle[1]);
    let mean = |of: &[usize]| of.iter().map(|&i| f.p[i]).sum::<f64>() / of.len() as f64;
    let inside: Vec<usize> = water.iter().copied().filter(|&i| far(i) < 5.0e-4).collect();
    let outside: Vec<usize> = (0..f.liquid)
        .filter(|&i| f.fluid[i] != 0 && far(i) > 1.6e-3)
        .collect();
    let jump = mean(&inside) - mean(&outside);
    assert!((jump / 72.0 - 1.0).abs() < 0.5, "{jump} Pa, 72 exact");
}

/// A fill inside another one of another fluid starts with its own velocity:
/// the drop in air with the rate of strain of 33 /s swings, the air is at
/// rest.
#[test]
fn a_fill_inside_another_fluid_keeps_its_velocity() {
    let mut c = case(
        "drop_swings_in_air.toml",
        &[("spacing = 5.0e-5", "spacing = 1.0e-4")],
    );
    c.time.end = 1.0e-5;
    c.output.particles_every = 0.0;
    let (k, _) = go(&c);
    let f = k.last.unwrap();
    let rate = |fluid: u8| {
        let of = (0..f.liquid).filter(|&i| f.fluid[i] == fluid);
        let (a, b) = of.fold((0.0, 0.0), |(a, b), i| {
            (a + f.v[i][0] * f.x[i][0], b + f.x[i][0] * f.x[i][0])
        });
        a / b
    };
    assert!((rate(0) - 33.0).abs() < 3.0, "{}", rate(0));
    assert!(rate(1).abs() < 3.0, "{}", rate(1));
}

/// The circle through points of a plane, by least squares of the
/// distances: its centre and radius.
fn circle_through(points: &[[f64; 2]]) -> ([f64; 2], f64) {
    let n = points.len() as f64;
    let mut c = [0, 1].map(|d| points.iter().map(|p| p[d]).sum::<f64>() / n);
    let far = |c: [f64; 2], p: &[f64; 2]| (p[0] - c[0]).hypot(p[1] - c[1]);
    let mut r = points.iter().map(|p| far(c, p)).sum::<f64>() / n;
    for _ in 0..50 {
        // Gauss–Newton steps on the centre and the radius
        let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
        for p in points {
            let d = far(c, p);
            let row = [-(p[0] - c[0]) / d, -(p[1] - c[1]) / d, -1.0];
            for i in 0..3 {
                b[i] -= row[i] * (d - r);
                for j in 0..3 {
                    a[i][j] += row[i] * row[j];
                }
            }
        }
        for i in 0..3 {
            for j in i + 1..3 {
                let f = a[j][i] / a[i][i];
                for k in 0..3 {
                    a[j][k] -= f * a[i][k];
                }
                b[j] -= f * b[i];
            }
        }
        let mut step = [0.0; 3];
        for i in (0..3).rev() {
            let rest: f64 = (i + 1..3).map(|k| a[i][k] * step[k]).sum();
            step[i] = (b[i] - rest) / a[i][i];
        }
        c = [c[0] + step[0], c[1] + step[1]];
        r += step[2];
    }
    (c, r)
}

/// A drop on a wall in no gravity (2D, 20 particles over the radius), set
/// down as half a disc, comes to rest as the part of a circle that meets
/// the wall at the contact angle of the wall, 60° and 120°: the angle of
/// the circle through the particles of the free surface more than two
/// spacings above the wall (the surface lies half a spacing beyond them),
/// within 5°. It keeps its place and its particles, and has the pressure of
/// that circle inside. The wall under it bears no load: the surface pulls
/// at it along itself with γ at both edges, 2 γ sin θ away from the wall,
/// as much as the pressure of the drop pushes; with particles the pull
/// comes out 1 to 1.25 of that, and the load stays below a fifth of it.
#[test]
fn a_drop_on_a_wall_takes_the_contact_angle() {
    for angle in [60.0_f64, 120.0] {
        let c = case(
            "drop_on_wall.toml",
            &[
                ("contact_angle = 120", &format!("contact_angle = {angle}")),
                ("end = 0.1", "end = 0.06"),
            ],
        );
        let (gamma, dx) = (c.fluid.surface_tension, c.sph.spacing);
        let (k, s) = go(&c);
        let f = k.last.unwrap();
        let wall = f.x[f.liquid..]
            .iter()
            .map(|x| x[1])
            .fold(f64::MIN, f64::max)
            + 0.5 * dx;
        let outer: Vec<[f64; 2]> = (0..f.liquid)
            .filter(|&i| f.surface[i] && f.x[i][1] > wall + 2.0 * dx)
            .map(|i| [f.x[i][0], f.x[i][1]])
            .collect();
        assert!(outer.len() > 20, "{} particles", outer.len());
        let (centre, r) = circle_through(&outer);
        let r = r + 0.5 * dx;
        let found = ((wall - centre[1]) / r).acos().to_degrees();
        // the circle with the area of the liquid at the angle of the wall
        let a = angle.to_radians();
        let exact = (s.particles as f64 * dx * dx / (a - a.sin() * a.cos())).sqrt();
        let (mut p, mut n) = (0.0, 0);
        for i in 0..f.liquid {
            let x = f.x[i];
            if (x[0] - centre[0]).hypot(x[1] - centre[1]) < r - 3.0 * dx && x[1] > wall + 3.0 * dx {
                p += f.p[i];
                n += 1;
            }
        }
        let p = p / f64::from(n);
        let late: Vec<f64> = k
            .rows
            .iter()
            .filter(|m| m.time > 0.03)
            .map(|m| m.loads[0].force[1])
            .collect();
        let load = late.iter().sum::<f64>() / late.len() as f64;
        let pull = 2.0 * gamma * a.sin();
        println!(
            "{angle}°: {found:.1}°, radius {r:.3e} (exact {exact:.3e}), centre at {:.2e}, {p:.1} Pa inside (exact {:.1}), load on the wall {load:+.4} N/m ({:+.3} of the pull of the surface)",
            centre[0],
            gamma / exact,
            load / pull
        );
        assert!((found - angle).abs() < 5.0, "{angle}: {found}");
        assert!((r / exact - 1.0).abs() < 0.05, "{angle}: radius {r}");
        assert!(centre[0].abs() < 2.0 * dx, "{angle}: at {}", centre[0]);
        assert!((p * exact / gamma - 1.0).abs() < 0.05, "{angle}: {p} Pa");
        assert!(load.abs() < 0.2 * pull, "{angle}: load {load}");
    }
}
