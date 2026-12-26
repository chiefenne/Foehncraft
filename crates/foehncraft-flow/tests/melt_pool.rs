//! Melt pools below a moving beam, stage M4 of step 41: the beam and the
//! flow by surface tension against their exact solutions,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_pool_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

/// Runs `text` and gives the last row of `probes.csv` by its columns.
fn probes(text: &str, name: &str) -> impl Fn(&str) -> f64 {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let r = run(&case, name, &dir, |_| {}).unwrap();
    let h = r.solves[0].transient.as_ref().unwrap();
    assert!(h.heat_relative_max.unwrap() < 1e-7, "{h:?}");
    let t = std::fs::read_to_string(dir.join("probes.csv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let mut rows = t.lines().filter(|l| !l.starts_with('#'));
    let words = |l: &str| l.split(',').map(str::to_string).collect::<Vec<_>>();
    let head = words(rows.next().unwrap());
    let row = words(rows.next_back().unwrap());
    move |column| {
        let at = head.iter().position(|c| c == column).unwrap();
        row[at].parse().unwrap()
    }
}

/// The temperature rise (K) at `x` and the time `t` below 20 W in a beam of
/// σ = 50 µm that runs along x at 0.5 m/s over a half space: the sum of
/// Gaussian spots that spread (s = u² takes the root out of the integral).
fn below_the_beam(x: [f64; 3], t: f64) -> f64 {
    let (power, speed, sigma, rho_c, k) = (20.0, 0.5, 5.0e-5_f64, 4.8e6, 25.0);
    let a = k / rho_c;
    let n = 4000;
    let du = f64::sqrt(t) / f64::from(n);
    (0..n)
        .map(|i| {
            let u = (f64::from(i) + 0.5) * du;
            let s = u * u;
            let wide = sigma * sigma + 2.0 * a * s;
            let r2 = (x[0] - speed * (t - s)).powi(2) + x[1] * x[1];
            2.0 * power / (rho_c * (4.0 * PI * a).sqrt())
                * (-r2 / (2.0 * wide)).exp()
                / (2.0 * PI * wide)
                * (-x[2] * x[2] / (4.0 * a * s)).exp()
                * 2.0
                * du
        })
        .sum()
}

/// A beam runs over a plate: four places against the exact temperature
/// (found: within 1 % of the hottest one on these cells of 20 µm).
#[test]
fn a_beam_heats_a_plate_as_the_exact_solution_says() {
    let t = text("melt_pool_conduction.toml");
    let (head, rest) = t.split_once("[mesh.generate]").unwrap();
    let (_, rest) = rest.split_once("[fluid]").unwrap();
    let mut t = format!(
        "{head}[mesh.generate]\ntype = \"hex\"\nlower = [-0.0002, 0.0, -0.00028]\n\
         upper = [0.0004, 0.00028, 0.0]\ncells = [30, 14, 14]\n[fluid]{rest}"
    );
    t = with(&t, "end_time = 1.6e-3", "end_time = 4.0e-4");
    let places = [
        [2.1e-4, 1.0e-5, -1.0e-5],
        [1.1e-4, 1.0e-5, -1.0e-5],
        [1.9e-4, 7.0e-5, -1.0e-5],
        [1.5e-4, 1.0e-5, -7.0e-5],
    ];
    for (i, x) in places.iter().enumerate() {
        t += &format!("[[output.probes]]\nname = \"p{i}\"\npoint = {x:?}\n");
    }
    let found = probes(&t, "beam");
    let exact: Vec<f64> = places.iter().map(|&x| below_the_beam(x, 4.0e-4)).collect();
    let top = exact.iter().copied().fold(0.0, f64::max);
    for (i, e) in exact.iter().enumerate() {
        let rise = found(&format!("p{i}_T")) - 300.0;
        assert!(
            (rise - e).abs() < 0.03 * top,
            "place {i}: {rise:.1} K, exact {e:.1} K, the hottest {top:.1} K"
        );
    }
}

/// The surface tension pulls a layer of melt to the cold side: the speed in
/// the middle at two heights against u = τ/(4 μ H) (3 z² − 2 H z).
#[test]
fn a_layer_flows_as_its_surface_tension_pulls() {
    let t = text("melt_pool_layer.toml");
    let t = with(&t, "cells = [100, 20, 1]", "cells = [40, 10, 1]");
    let t = with(&t, "time_step = 0.01", "time_step = 0.02");
    let t = with(&t, "end_time = 6.0", "end_time = 5.0");
    let t = format!(
        "{t}\n[[output.probes]]\nname = \"top\"\npoint = [0.004875, 0.00095, 0.0005]\n\
         [[output.probes]]\nname = \"low\"\npoint = [0.004875, 0.00035, 0.0005]\n"
    );
    let found = probes(&t, "layer");
    for (name, z) in [("top", 0.95), ("low", 0.35)] {
        let u = found(&format!("{name}_u"));
        let exact = 5.0e-3 * (3.0 * z * z - 2.0 * z);
        assert!(
            (u - exact).abs() < 0.02 * 5.0e-3,
            "{name}: {u:.3e} m/s, exact {exact:.3e} m/s"
        );
    }
}

/// What `[energy.melting.pool]` refuses.
#[test]
fn a_melt_pool_refuses_what_it_does_not_have() {
    let code = |t: &str| {
        let e = match FlowCase::from_toml(t, &cases()) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &out("refused"), |_| {}).err().unwrap(),
        };
        diag::of_error(&e).code.to_string()
    };
    let base = text("melt_pool_conduction.toml");
    for (a, b, want) in [
        ("surface = \"zmax\"", "surface = \"top\"", "MEL001"),
        ("absorptivity = 1.0", "absorptivity = 1.1", "MEL001"),
        ("diameter = 2.0e-4", "diameter = 0.0", "MEL001"),
        (
            "surface = \"zmax\"",
            "surface = \"zmax\"\nemissivity = 1.5",
            "MEL001",
        ),
        (
            "[boundary.zmax]\ntype = \"slip-wall\"",
            "[boundary.zmax]\ntype = \"wall\"",
            "MEL001",
        ),
        (
            "[boundary.zmax]\ntype = \"slip-wall\"",
            "[boundary.zmax]\ntype = \"slip-wall\"\n[boundary.zmax.energy]\nheat_flux = 1.0",
            "MEL001",
        ),
    ] {
        assert_eq!(code(&with(&base, a, b)), want, "{a} -> {b}");
    }
}
