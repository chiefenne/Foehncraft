use foehncraft_sph::Error;
use foehncraft_sph::case::{Backend, Case, Precision, StabilisationSpec, TurbulenceSpec, WallSpec};
use foehncraft_sph::fill;
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::{Frame, Monitor, Observer, Summary, resume, run};
use std::path::Path;

/// Keeps what a run reports.
#[derive(Default)]
struct Keep {
    rows: Vec<Monitor>,
    first: Option<Frame>,
    last: Option<Frame>,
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
        let zeros: Vec<f64> = (1..r.len())
            .filter(|&k| r[k - 1].1 * r[k].1 < 0.0)
            .map(|k| r[k - 1].0 + (r[k].0 - r[k - 1].0) * r[k - 1].1 / (r[k - 1].1 - r[k].1))
            .collect();
        assert!(zeros.len() >= 4, "{zeros:?}");
        let period = 2.0 * (zeros[zeros.len() - 1] - zeros[0]) / (zeros.len() - 1) as f64;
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
/// heavy as the water and with air.
#[test]
fn sloshing_under_a_gas_keeps_the_period() {
    let (g, k) = (9.81, std::f64::consts::PI);
    for (light, name) in [(200.0, "a heavy gas"), (1.2, "air")] {
        let c = case(
            "sloshing_two_fluids.toml",
            &[("density = 200.0", &format!("density = {light:?}"))],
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
        assert!(height > 0.85 && height < 1.02, "{name}: {height}");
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

/// A run that stops and goes on from its restart file has the bits of a run
/// that does not stop, on the CPU and with the GPU kernels, with walls that
/// turn; the file goes through the disk.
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
    ] {
        let time = "\n[time]\n";
        let mut c = if more == "full" {
            full_drum()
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
/// a turning liquid.
#[test]
fn gpu_kernels_agree_with_the_cpu_solver() {
    for (file, end, spacing) in [
        ("still_water.toml", 0.3, Some(0.04)),
        ("drum_with_bars.toml", 0.05, None),
        ("column_on_block.toml", 0.1, Some(0.05)),
        ("column_on_block.toml", 0.11, Some(0.05)),
        ("water_column.toml", 0.12, Some(0.004)),
        ("disc_in_housing.toml", 0.01, Some(0.0125)),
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
        for (p, q) in ma.loads.iter().zip(&mb.loads) {
            let size = p
                .force
                .iter()
                .chain(&p.torque)
                .fold(1e-6, |m: f64, v| m.max(v.abs()));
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

struct Trace;
impl Observer for Trace {
    fn monitor(&mut self, _: &Monitor) -> Result<(), Error> {
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        let mut best = (0.0f64, 0);
        for i in 0..f.liquid {
            let s = (f.v[i][0].powi(2) + f.v[i][1].powi(2)).sqrt();
            if s > best.0 {
                best = (s, i);
            }
        }
        let i = best.1;
        let (mut pa, mut pw, mut na, mut nw) = (0.0, 0.0, 0, 0);
        let (mut ra, mut rw) = ((f64::MAX, f64::MIN), (f64::MAX, f64::MIN));
        for j in 0..f.liquid {
            if f.fluid[j] == 0 {
                pw += f.p[j];
                nw += 1;
                rw = (rw.0.min(f.rho[j]), rw.1.max(f.rho[j]));
            } else {
                pa += f.p[j];
                na += 1;
                ra = (ra.0.min(f.rho[j]), ra.1.max(f.rho[j]));
            }
        }
        println!(
            "t {:.3} vmax {:.3} at ({:.3}, {:.3}) fluid {} p {:.1} rho {:.4}; mean p water {:.1} other {:.1}; rho water {:.2}..{:.2} other {:.4}..{:.4}",
            f.time, best.0, f.x[i][0], f.x[i][1], f.fluid[i], f.p[i], f.rho[i],
            pw / nw as f64, pa / na as f64, rw.0, rw.1, ra.0, ra.1
        );
        if std::env::var("NEAR").is_ok() && best.0 > 0.03 {
            for j in 0..f.liquid {
                let d = ((f.x[j][0] - f.x[i][0]).powi(2) + (f.x[j][1] - f.x[i][1]).powi(2)).sqrt();
                if d < 0.025 {
                    println!(
                        "    {} ({:.4}, {:.4}) v ({:.3}, {:.3}) p {:.1} rho {:.4} surface {}",
                        f.fluid[j], f.x[j][0], f.x[j][1], f.v[j][0], f.v[j][1], f.p[j], f.rho[j], f.surface[j]
                    );
                }
            }
        }
        Ok(())
    }
}

#[test]
#[ignore]
fn trace_two_layers() {
    let spec = std::env::var("TRACE").unwrap_or_default();
    let mut change: Vec<(String, String)> = vec![(
        "particles_every = 0.5".into(),
        "particles_every = 0.02".into(),
    )];
    for part in spec.split(';').filter(|s| !s.is_empty()) {
        let (a, b) = part.split_once("=>").unwrap();
        change.push((a.replace("\\n", "\n"), b.replace("\\n", "\n")));
    }
    let refs: Vec<(&str, &str)> = change.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let c = case("two_layers.toml", &refs);
    let r = run(&c, &mut Trace);
    println!("{:?}", r.map(|s| s.lost));
}

#[test]
#[ignore]
fn trace_sloshing() {
    let file = std::env::var("CASE").unwrap_or("sloshing_two_fluids.toml".into());
    let spec = std::env::var("TRACE").unwrap_or_default();
    let mut change: Vec<(String, String)> = Vec::new();
    for part in spec.split(';').filter(|s| !s.is_empty()) {
        let (a, b) = part.split_once("=>").unwrap();
        change.push((a.replace("\\n", "\n"), b.replace("\\n", "\n")));
    }
    let refs: Vec<(&str, &str)> = change.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let c = case(&file, &refs);
    let mut m = Mode::default();
    let r = run(&c, &mut m);
    let (period, height) = m.period_and_height();
    println!(
        "{file} {spec}: period {period:.4} s, height after a period {height:.3}, fastest {:.3} m/s, {:?}",
        m.fastest,
        r.map(|s| s.lost)
    );
    if std::env::var("ROWS").is_ok() {
        for (t, a) in m.rows.iter().step_by(5) {
            println!("  {t:.2} {:.2}", 1e3 * a);
        }
    }
}
