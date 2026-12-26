//! A melt that can be compressed (step 41, stage P3, D556):
//! `[vof.phase.pvt]`, docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_packing_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

/// `a` replaced by `b`; fails when the case does not hold `a`.
fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

fn code(text: &str) -> String {
    let e = match FlowCase::from_toml(text, &cases()) {
        Ok(c) => {
            let dir = out("refused");
            let e = run(&c, "refused", &dir, |_| {}).unwrap_err();
            let _ = std::fs::remove_dir_all(&dir);
            e
        }
        Err(e) => e,
    };
    diag::of_error(&e).code.to_string()
}

/// The last row of the column `column` of the table `file` of a run.
fn last(dir: &Path, file: &str, column: &str) -> f64 {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap();
    let row = lines.next_back().unwrap();
    row.split(',').nth(k).unwrap().parse().unwrap()
}

/// The run of a case text; its folder is the caller's to remove.
fn ran(text: &str, name: &str) -> PathBuf {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    dir
}

/// The exact pressure (above the start) of ∂p/∂t = D ∂²p/∂x² on 0..length
/// with p(0, t) = level · min(t/ramp, 1) and a wall at the far end, at `x`
/// and the time `end`: implicit steps on 400 cells, far finer than the run.
fn spreading(end: f64, length: f64, d: f64, level: f64, ramp: f64, x: f64) -> f64 {
    let (n, dt) = (400_usize, 1.0e-5_f64);
    let dx = length / n as f64;
    let r = d * dt / (dx * dx);
    let mut p = vec![0.0_f64; n];
    let (mut c, mut b) = (vec![0.0_f64; n], vec![0.0_f64; n]);
    let mut t = 0.0;
    while t < end - 0.5 * dt {
        t += dt;
        // Thomas' algorithm on the rows -r, diagonal, -r
        for i in 0..n {
            let diagonal = match i {
                0 => 1.0 + 3.0 * r,
                i if i == n - 1 => 1.0 + r,
                _ => 1.0 + 2.0 * r,
            };
            let rhs = p[i]
                + if i == 0 {
                    2.0 * r * level * (t / ramp).min(1.0)
                } else {
                    0.0
                };
            let (below, before) = if i == 0 {
                (0.0, 0.0)
            } else {
                (c[i - 1], b[i - 1])
            };
            let m = diagonal + r * below;
            c[i] = -r / m;
            b[i] = (rhs + r * before) / m;
        }
        p[n - 1] = b[n - 1];
        for i in (0..n - 1).rev() {
            p[i] = b[i] - c[i] * p[i + 1];
        }
    }
    let k = ((x / dx - 0.5).floor().max(0.0) as usize).min(n - 2);
    let w = x / dx - 0.5 - k as f64;
    p[k] * (1.0 - w) + p[k + 1] * w
}

/// Pressure spreads through a compressible melt between two walls like
/// heat, with D = H² / (12 η κ): the three probes of the case against the
/// exact law at 0.1 s (found: within 1.5 % of the gate pressure on these 8
/// cells across; the mobility of the row sum, Δt/ρ, is 17 % off), and the
/// melt gains the mass that the compression takes.
#[test]
fn pressure_spreads_through_a_compressible_melt_as_heat_does() {
    let t = text("melt_pressure_diffusion.toml");
    let t = with(&t, "steps = 1000", "steps = 500");
    let dir = ran(&t, "spreading");
    let (length, h, eta, kappa) = (0.040_f64, 0.002_f64, 5000.0_f64, 1.0e-8_f64);
    let (level, ramp, air) = (5.0e5_f64, 0.02_f64, 101_325.0_f64);
    let d = h * h / (12.0 * eta * kappa);
    let mut mean = 0.0;
    for (name, x) in [("quarter", 0.01025), ("middle", 0.02025), ("end", 0.03975)] {
        let found = last(&dir, "probes.csv", &format!("{name}_p")) - air;
        let exact = spreading(0.1, length, d, level, ramp, x);
        assert!(
            (found - exact).abs() < 0.025 * level,
            "{name}: {found:.0} Pa, the exact law gives {exact:.0} Pa"
        );
        mean += exact / 3.0;
    }
    // the mass gain: between that of the lowest and the highest pressure
    let mass = last(&dir, "vof.csv", "pvt_mass");
    let _ = std::fs::remove_dir_all(&dir);
    let gain = mass / (1000.0 * length * h * 0.001) - 1.0;
    assert!(
        gain > 0.5 * kappa * mean && gain < kappa * level,
        "the melt gained {gain:.3e} of its mass, the mean pressure gives about {:.3e}",
        kappa * mean
    );
}

/// A melt heated in a closed cavity cannot expand: its pressure rises by
/// β ΔT / κ (9.998 bar for the 99.95 K that the middle has gained after
/// 8 s), and the mass in the cavity stays what it was.
#[test]
fn a_heated_melt_in_a_closed_cavity_builds_its_exact_pressure() {
    let dir = ran(&text("melt_heated_cavity.toml"), "heated");
    let (beta, kappa, air) = (1.0e-5_f64, 1.0e-9_f64, 101_325.0_f64);
    let rise = last(&dir, "probes.csv", "centre_p") - air;
    let warmer = last(&dir, "probes.csv", "centre_T") - 500.0;
    let mass = last(&dir, "vof.csv", "pvt_mass");
    let _ = std::fs::remove_dir_all(&dir);
    let exact = beta * warmer / kappa;
    assert!(warmer > 99.0, "the middle is only {warmer:.2} K warmer");
    assert!(
        (rise / exact - 1.0).abs() < 2e-3,
        "the pressure rose by {rise:.1} Pa, β ΔT / κ = {exact:.1} Pa"
    );
    assert!(
        (mass / 5.0e-6 - 1.0).abs() < 1e-6,
        "the cavity holds {mass:.9e} kg of 5e-6"
    );
}

/// The same melt in a mould that gives: the cavity widens by C p, so the
/// pressure p is that of β ΔT = κ p + ln(1 + C p), about half as high with
/// C = κ.
#[test]
fn a_mould_that_gives_takes_pressure_off_a_heated_melt() {
    let t = text("melt_heated_cavity.toml");
    let t = with(
        &t,
        "compressibility = 1.0e-9 ",
        "mould_compliance = 1.0e-9\ncompressibility = 1.0e-9 ",
    );
    let dir = ran(&t, "gives");
    let (beta, kappa, give, air) = (1.0e-5_f64, 1.0e-9_f64, 1.0e-9_f64, 101_325.0_f64);
    let rise = last(&dir, "probes.csv", "centre_p") - air;
    let warmer = last(&dir, "probes.csv", "centre_T") - 500.0;
    let mass = last(&dir, "vof.csv", "pvt_mass");
    let _ = std::fs::remove_dir_all(&dir);
    let mut exact = 0.0;
    for _ in 0..50 {
        exact = (beta * warmer - (give * exact).ln_1p()) / kappa * 0.5 + 0.5 * exact;
    }
    assert!(
        (rise / exact - 1.0).abs() < 2e-3,
        "the pressure rose by {rise:.1} Pa, the exact law gives {exact:.1} Pa"
    );
    assert!(
        (mass / 5.0e-6 - 1.0).abs() < 1e-6,
        "the cavity holds {mass:.9e} kg of 5e-6"
    );
}

/// The other way round: a melt cooled in a closed cavity carries no
/// tension. Its pressure stays that of the air, it comes off the wall, and
/// the void takes the volume the melt gave up, 1 − exp(−β ΔT).
#[test]
fn a_cooled_melt_in_a_closed_cavity_leaves_a_void() {
    let t = text("melt_heated_cavity.toml");
    let t = with(
        &t,
        "reference_temperature = 500.0 ",
        "reference_temperature = 600.0 ",
    );
    let t = with(&t, "\ninitial = 500.0", "\ninitial = 600.0");
    let t = with(&t, "\ntemperature = 600.0", "\ntemperature = 500.0");
    let dir = ran(&t, "cooled");
    let (beta, air, cavity) = (1.0e-5_f64, 101_325.0_f64, 5.0e-9_f64);
    let pressure = last(&dir, "probes.csv", "centre_p") - air;
    let colder = 600.0 - last(&dir, "probes.csv", "centre_T");
    let volume = last(&dir, "vof.csv", "volume");
    let mass = last(&dir, "vof.csv", "pvt_mass");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(
        pressure.abs() < 1000.0,
        "the pressure lies {pressure:.1} Pa from that of the air"
    );
    let exact = 1.0 - (-beta * colder).exp();
    let void = 1.0 - volume / cavity;
    assert!(
        (void / exact - 1.0).abs() < 0.01,
        "the void takes {void:.4e} of the cavity, the law gives {exact:.4e}"
    );
    assert!(
        (mass / 5.0e-6 - 1.0).abs() < 1e-6,
        "the cavity holds {mass:.9e} kg of 5e-6"
    );
}

/// Filling, holding and letting go (the gallery case, cut short at 0.8 s
/// with the gate let go at 0.6 s): the cavity is full before the holding
/// pressure comes, the holding pressure presses more melt in, the end of
/// the cavity lies below the gate while melt still flows, and melt runs
/// back out when the gate lets go, as much as the pressure had stored.
#[test]
fn a_holding_pressure_presses_more_melt_into_the_full_cavity() {
    let t = text("mould_packing_slit.toml");
    let t = with(&t, "(t - 3.0)/0.05", "(t - 0.6)/0.05");
    let t = with(&t, "end_time = 4.0", "end_time = 0.8");
    let dir = ran(&t, "cycle");
    let column = |file: &str, name: &str| -> Vec<f64> {
        let t = std::fs::read_to_string(dir.join(file)).unwrap();
        let mut lines = t.lines().filter(|l| !l.starts_with('#'));
        let k = (lines.next().unwrap().split(','))
            .position(|c| c == name)
            .unwrap();
        lines
            .map(|row| row.split(',').nth(k).unwrap().parse().unwrap())
            .collect()
    };
    let time = column("vof.csv", "time");
    let (mass, volume) = (column("vof.csv", "pvt_mass"), column("vof.csv", "volume"));
    let (gate, end) = (
        column("probes.csv", "gate_p"),
        column("probes.csv", "end_p"),
    );
    let _ = std::fs::remove_dir_all(&dir);
    let at = |t: f64| time.iter().position(|v| *v >= t).unwrap();
    let (filled, held, gone) = (at(0.25), at(0.58), time.len() - 1);
    assert!(
        (volume[filled] / 8.0e-8 - 1.0).abs() < 1e-6,
        "the cavity holds {:.6e} m³ of melt at 0.25 s",
        volume[filled]
    );
    let gain = mass[held] / mass[filled] - 1.0;
    assert!(
        gain > 0.02 && gain < 0.06,
        "the holding pressure pressed {:.2} % more melt in",
        100.0 * gain
    );
    // (a row of cells that passes the transition of the Tait law changes
    // its volume at once: the weight may fall back by 0.1 %)
    let mut peak = 0.0_f64;
    for m in &mass[filled..=held] {
        peak = peak.max(*m);
        assert!(
            *m > peak * (1.0 - 1e-3),
            "the weight of the part falls from {peak:.5e} to {m:.5e} kg under the holding pressure"
        );
    }
    assert!(
        (gate[held] - 4.01e7).abs() < 2.0e5 && end[held] < gate[held] && end[held] > 3.8e7,
        "gate {:.4e} Pa, end {:.4e} Pa under a holding pressure of 400 bar",
        gate[held],
        end[held]
    );
    // (the hot melt gives back what the pressure had stored, and no more:
    // a void takes only room that cooling melt gives up, so a dip of the
    // pressure at the gate does not blow melt out)
    assert!(
        mass[gone] < mass[held] - 0.5 * (mass[held] - mass[filled])
            && mass[gone] > 0.99 * mass[filled],
        "weight {:.4e} kg full, {:.4e} kg held, {:.4e} kg after the gate let go",
        mass[filled],
        mass[held],
        mass[gone]
    );
    assert!(
        volume[gone] > 0.995 * 8.0e-8,
        "{:.4e} m³ of melt are left in the cavity of 8e-8 m³",
        volume[gone]
    );
}

/// What a `pvt` table refuses.
#[test]
fn a_pvt_table_refuses_what_it_does_not_have() {
    let t = text("melt_pressure_diffusion.toml");
    let none = with(&t, "compressibility = 1.0e-8", "compressibility = -1.0e-8");
    assert_eq!(code(&none), "PVT001");
    let both = with(
        &t,
        "name = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5",
        "name = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5\n[vof.phase.pvt]\n\
         compressibility = 1.0e-8",
    );
    assert_eq!(code(&both), "PVT002");
    let cold = with(
        &t,
        "compressibility = 1.0e-8",
        "compressibility = 1.0e-8\nexpansion = 1.0e-4\nreference_temperature = 500.0",
    );
    assert_eq!(code(&cold), "PVT002");
}

/// Friction beside a frozen layer: the lower half of a slit is frozen (its
/// viscosity is the cap, five million times that of the melt), the lid
/// shears the upper half. The heat is τ γ̇ = η (U/g)² in the melt and
/// nothing in the frozen layer; the velocity reaches zero at the first centre
/// of the frozen cells, so the gap g is half a cell wider than the melt. (The dissipation of the
/// cell gradients put the cap on the shear of the melt here.)
#[test]
fn friction_heats_the_melt_and_not_the_frozen_layer_beside_it() {
    let t = text("melt_heated_cavity.toml");
    let (head, rest) = t.split_once("[vof.phase.pvt]").unwrap();
    let (_, rest) = rest.split_once("[[vof.phase]]").unwrap();
    let (middle, _) = rest.split_once("[energy]").unwrap();
    let head = with(
        head,
        "index = 1.0",
        "index = 1.0\nmax = 5.0e9\nno_flow_temperature = 450.0",
    );
    let head = with(&head, "cells = [20, 8, 1]", "cells = [20, 16, 1]");
    // (almost no conduction: the cold layer would cool the melt beside it)
    let head = with(&head, "conductivity = 0.2\n", "conductivity = 2.0e-4\n");
    let t = format!(
        r#"{head}[[vof.phase]]{middle}[energy]
initial = "if(y < 0.0005, 400.0, 500.0)"
viscous_heating = true

[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [0.1, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
algorithm = "piso"
outer_iterations = 3
log_every = 100

[time]
scheme = "bdf1"
time_step = 1.0e-3
steps = 100

[output]
fields_every = 100

[[output.probes]]
name = "melt"
point = [0.002625, 0.00078125, 0.0005]
[[output.probes]]
name = "frozen"
point = [0.002625, 0.00021875, 0.0005]

[verification]
require_convergence = false
"#
    );
    let dir = ran(&t, "friction");
    let melt = last(&dir, "probes.csv", "melt_T") - 500.0;
    let frozen = last(&dir, "probes.csv", "frozen_T") - 400.0;
    let _ = std::fs::remove_dir_all(&dir);
    let gap = 0.0005 + 0.5 * 0.001 / 16.0;
    let exact = 1000.0 * (0.1_f64 / gap).powi(2) * 0.1 / (1000.0 * 2000.0);
    assert!(
        (melt / exact - 1.0).abs() < 0.02,
        "the melt warmed by {melt:.4} K, the exact heat gives {exact:.4} K"
    );
    assert!(
        frozen.abs() < 1e-3 * exact,
        "the frozen layer warmed by {frozen:.2e} K"
    );
}
