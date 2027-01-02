//! The temperature of the particles (step 42, PO4).

use crate::checks::{Keep, case};
use foehncraft_sph::Error;
use foehncraft_sph::case::{Backend, Case};
use foehncraft_sph::output::write_particles;
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::{Frame, Monitor, Observer, resume, run};
use std::f64::consts::PI;
use std::path::Path;

const INNER: f64 = 0.05;
const OUTER: f64 = 0.1;

/// The liquid between two cylinders, its heat ρ c = 1e5 J/(m³ K) and k =
/// 200 W/(m K): the temperature is steady after half a second. The mean heat
/// flows after that, and the temperatures over the radius.
fn cylinders(inner: &str, outer: &str, energy: &str, turning: &str) -> (Monitor, Vec<(f64, f64)>) {
    let fluid =
        "viscosity = 1.0\nconductivity = 200.0\nspecific_heat = 100.0\ntemperature = 300.0\n";
    let heat = format!("[energy]\n{energy}\n[time]\nend = 3.0");
    let c = case(
        "rotating_cylinders.toml",
        &[
            ("spacing = 0.002", "spacing = 0.004"),
            ("start = \"packed\"", "start = \"packed\"\nmax_speed = 0.5"),
            ("viscosity = 1.0\n", fluid),
            ("name = \"outer\"", &format!("name = \"outer\"\n{outer}")),
            ("name = \"inner\"", &format!("name = \"inner\"\n{inner}")),
            ("[time]\nend = 2.0", &heat),
            ("omega = [0.0, 0.0, 10.0]", turning),
        ],
    );
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    let late: Vec<_> = k.rows.iter().filter(|m| m.time > 2.7).collect();
    let mut m = (*late.last().unwrap()).clone();
    let w = m.warmth.as_mut().unwrap();
    let mean =
        |f: &dyn Fn(&Monitor) -> f64| late.iter().map(|m| f(m)).sum::<f64>() / late.len() as f64;
    for (b, w) in w.walls.iter_mut().enumerate() {
        *w = mean(&|m| m.warmth.as_ref().unwrap().walls[b]);
    }
    w.friction = mean(&|m| m.warmth.as_ref().unwrap().friction);
    let f = k.last.unwrap();
    let at = (f.x[..f.liquid].iter().zip(&f.temperature)).map(|(x, t)| (x[0].hypot(x[1]), *t));
    (m, at.collect())
}

/// The largest error of the temperatures.
fn worst(at: &[(f64, f64)], exact: impl Fn(f64) -> f64) -> f64 {
    at.iter()
        .map(|(r, t)| (t - exact(*r)).abs())
        .fold(0.0, f64::max)
}

/// Heat from a wall with a temperature through the liquid into one with a
/// heat transfer coefficient, across a liquid at rest and one that is
/// sheared. (The order that the shear gives the particles conducts about 3 %
/// more across it, whatever the spacing.)
#[test]
fn heat_passes_between_cylinders() {
    for (turning, flow, profile) in [("", 0.02, 0.02), ("omega = [0.0, 0.0, 10.0]", 0.05, 0.05)] {
        let h = 4000.0;
        let (m, at) = cylinders(
            "temperature = 300.0",
            "heat_transfer_coefficient = 4000.0\nambient_temperature = 400.0",
            "",
            turning,
        );
        let (k, l) = (200.0, (OUTER / INNER).ln());
        let q = 100.0 / (l / (2.0 * PI * k) + 1.0 / (h * 2.0 * PI * OUTER));
        let w = m.warmth.unwrap();
        let off = [w.walls[0] / q - 1.0, w.walls[1] / -q - 1.0];
        let e = worst(&at, |r| 300.0 + q / (2.0 * PI * k) * (r / INNER).ln()) / 100.0;
        println!("{q}: {off:.4?}, {e:.4}");
        assert!(off.iter().all(|v| v.abs() < flow), "{off:?}");
        assert!(e < profile, "{e}");
    }
}

/// The friction of the turning cylinder heats the liquid between two walls of
/// one temperature.
#[test]
fn friction_heats_the_liquid() {
    let wall = "temperature = 300.0";
    let (m, at) = cylinders(
        wall,
        wall,
        "viscous_heating = true",
        "omega = [0.0, 0.0, 10.0]",
    );
    // u = A r + B/r, γ̇ = 2 B/r²
    let (i2, o2) = (INNER.powi(-2), OUTER.powi(-2));
    let b = 10.0 / (i2 - o2);
    let power = 4.0 * PI * b * b * (i2 - o2);
    let w = m.warmth.unwrap();
    let size = b * b / 200.0;
    let exact = |r: f64| {
        let share = (r / INNER).ln() / (OUTER / INNER).ln();
        300.0 + size * (i2 - 1.0 / (r * r) + (o2 - i2) * share)
    };
    let top = (0..100)
        .map(|k| exact(INNER + 0.0005 * f64::from(k)) - 300.0)
        .fold(0.0, f64::max);
    let e = worst(&at, exact) / top;
    let work = m.loads[1].torque[2] * -10.0;
    let off = [
        w.friction / power - 1.0,
        -(w.walls[0] + w.walls[1]) / w.friction - 1.0,
    ];
    println!("{power} {work}: {off:.4?}, {e:.4} of {top}");
    assert!(off[0].abs() < 0.05 && off[1].abs() < 0.01, "{off:?}");
    assert!(e < 0.06, "{e}");
}

fn block(more: &str, wall: &str) -> Case {
    let text = format!(
        "case_format = \"sph-0.2\"\n[sph]\ndimension = 2\nspacing = 0.0025\nwalls = \"no-slip\"\nviscous = \"implicit\"\ngravity = [0.0, 0.0, 0.0]\nmax_speed = 0.5\n\
         [fluid]\ndensity = 1000.0\nconductivity = 200.0\nspecific_heat = 10.0\ntemperature = 400.0\n{more}\
         [[fill]]\nshape = \"box\"\nlower = [-0.05, 0.0, 0.0]\nupper = [0.05, 0.05, 0.0]\n\
         [[wall]]\nname = \"plate\"\nshape = \"box\"\nlower = [-0.1, -0.05, 0.0]\nupper = [0.1, 0.0, 0.0]\n{wall}\n"
    );
    Case::from_toml(&text, Path::new(".")).unwrap()
}

/// A block on a plate, so small for its conductivity that it has one
/// temperature: the air cools its free sides, 0.2 m, and the plate heats
/// it with a given flux.
#[test]
fn air_cools_a_block() {
    let c = block(
        "viscosity = 10.0\n[energy]\nsurface = { heat_transfer_coefficient = 50.0, ambient_temperature = 300.0, emissivity = 0.5 }\n[time]\nend = 1.0\n[output]\nmonitor_every = 0.1\n",
        "heat_flux = 2000.0",
    );
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    // W/m into 50 J/(m K)
    let (mut t, dt) = (400.0_f64, 1e-4);
    for _ in 0..10_000 {
        let out = 50.0 * (300.0 - t) + 0.5 * 5.670_374e-8 * (300.0_f64.powi(4) - t.powi(4));
        t += dt * (0.2 * out + 200.0) / 50.0;
    }
    let w = k.rows.last().unwrap().warmth.clone().unwrap();
    println!("{w:?}, exact {t}");
    assert!((w.walls[0] / 200.0 - 1.0).abs() < 0.03, "{w:?}");
    assert!(
        ((w.temperature[1] - 400.0) / (t - 400.0) - 1.0).abs() < 0.05,
        "{w:?} {t}"
    );
    assert!(w.temperature[2] - w.temperature[0] < 3.0);
}

/// Each particle has the viscosity of its temperature, and the heat of all is
/// kept when no wall and no surface takes some.
#[test]
fn the_law_reads_the_temperature_of_the_particle() {
    let law = "rheology = { model = \"power_law\", consistency = 10.0, index = 1.0, shift = \"arrhenius\", activation_energy = 4e4, reference_temperature = 400.0 }\n";
    let hot = "[[fill]]\nshape = \"box\"\nlower = [-0.05, 0.0, 0.0]\nupper = [0.0, 0.05, 0.0]\ntemperature = 440.0\n[energy]\n[time]\nend = 0.002\n";
    let c = block(&format!("{law}{hot}"), "");
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    let w = k.rows.last().unwrap().warmth.clone().unwrap();
    println!("{w:?}");
    let first = k.first.unwrap();
    let start = first.temperature[..first.liquid].iter().sum::<f64>() / first.liquid as f64;
    assert!((w.temperature[1] - start).abs() < 1e-3, "{w:?} {start}");
    assert!(w.temperature[0] < 405.0 && w.temperature[2] > 435.0);
    let f = k.last.unwrap();
    for (t, mu) in f.temperature[..f.liquid].iter().zip(&f.viscosity) {
        // (the viscosity is that of the step before)
        let exact = 10.0 * (4e4 / 8.314_462_618 * (1.0 / t - 1.0 / 400.0)).exp();
        assert!((mu / exact - 1.0).abs() < 0.05, "{t}: {mu} {exact}");
    }
}

#[derive(Default)]
struct Stops(Vec<Checkpoint>, Option<Frame>);

impl Observer for Stops {
    fn monitor(&mut self, _: &Monitor) -> Result<(), Error> {
        Ok(())
    }
    fn frame(&mut self, f: &Frame) -> Result<(), Error> {
        self.1 = Some(f.clone());
        Ok(())
    }
    fn checkpoint(&mut self, k: &Checkpoint) -> Result<(), Error> {
        self.0.push(k.clone());
        Ok(())
    }
}

/// Liquid of another temperature comes out of a nozzle, and a restart keeps
/// the bits of the temperatures.
#[test]
fn a_hot_jet_goes_on_from_a_restart() {
    let nozzle = "[[nozzle]]\nname = \"a\"\ndiameter = 0.01\nposition = [0.0, 0.08, 0.0]\ndirection = [0.0, -1.0, 0.0]\nflow = 5.0\ntemperature = 420.0\n";
    let mut c = block(
        &format!(
            "viscosity = 10.0\n[energy]\nviscous_heating = true\n{nozzle}[time]\nend = 0.08\n[output]\nrestart_every = 0.04\n"
        ),
        "temperature = 380.0",
    );
    c.fluid.conductivity = Some(2.0);
    let mut a = Stops::default();
    run(&c, &mut a).unwrap();
    let file = std::env::temp_dir().join(format!("sph-heat-{}.sph", std::process::id()));
    a.0[0].write(&file).unwrap();
    let k = Checkpoint::read(&file).unwrap();
    let _ = std::fs::remove_file(&file);
    assert!(k == a.0[0]);
    let mut b = Stops::default();
    resume(&c, Some(k.clone()), &mut b).unwrap();
    assert!(a.0.last() == b.0.last(), "other bits");
    let f = a.1.unwrap();
    let free = (0..f.liquid).filter(|i| f.nozzle[*i] == 0 && f.x[*i][1] > 0.055);
    let jet: Vec<f64> = free.map(|i| f.temperature[i]).collect();
    assert!(jet.len() > 10 && jet.iter().all(|t| *t > 410.0), "{jet:?}");
    // another case than that of the file
    let plain = block("viscosity = 10.0\n[time]\nend = 0.1\n", "");
    assert_eq!(resume(&plain, Some(k), &mut b).unwrap_err().code, "SPH006");
}

/// What the keys do not allow.
#[test]
fn wrong_heat_is_refused() {
    let base = "viscosity = 10.0\n[time]\nend = 1.0\n";
    for (more, wall, word) in [
        ("", "temperature = 300.0", "[energy]"),
        (
            "[energy]\n",
            "temperature = 300.0\nheat_flux = 1.0",
            "one of",
        ),
        (
            "[energy]\n",
            "heat_transfer_coefficient = 3.0",
            "belong together",
        ),
        (
            "[energy]\nsurface = { ambient_temperature = 300.0, emissivity = 2.0 }\n",
            "",
            "emissivity",
        ),
    ] {
        let e = std::panic::catch_unwind(|| block(&format!("{base}{more}"), wall)).unwrap_err();
        let e = e.downcast_ref::<String>().unwrap();
        assert!(e.contains(word), "{e}");
    }
    let mut c = block(&format!("{base}[energy]\n"), "");
    c.run.backend = Backend::CpuKernels;
    let e = run(&c, &mut Keep::default()).unwrap_err();
    assert!(
        e.message.contains("[energy]") || e.message.contains("implicit"),
        "{}",
        e.message
    );
}

/// `[output] walls = false` shortens every field of the particle files, also
/// those of nozzles, flow laws and temperatures.
#[test]
fn particle_files_without_walls_have_fields_of_one_length() {
    let law = "conductivity = 1.0\nspecific_heat = 100.0\ntemperature = 300.0\n\
               [fluid.rheology]\nmodel = \"power_law\"\nconsistency = 1.0\nindex = 0.5\n";
    let mut c = case(
        "rotating_cylinders.toml",
        &[
            ("spacing = 0.002", "spacing = 0.005"),
            ("viscosity = 1.0\n", law),
            ("[time]\nend = 2.0", "[energy]\n[time]\nend = 0.01"),
        ],
    );
    c.output.walls = true;
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    let mut f = k.last.unwrap();
    f.nozzle = vec![0; f.x.len()];
    assert!(f.liquid < f.x.len() && f.viscosity.len() == f.x.len());
    assert_eq!(f.temperature.len(), f.x.len());
    f.without_walls();
    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("without_walls.vtkhdf");
    write_particles(&file, "without walls", &f, 0.005, 0.01, 1.0, &[1000.0]).unwrap();
}
