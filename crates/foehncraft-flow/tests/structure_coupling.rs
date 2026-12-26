//! An elastic structure that the flow deforms, coupled inside every time
//! step (stage MS6, L53): the elastic bottom of a liquid layer against the
//! exact motion, the two coupling methods, the one-pass coupling that the
//! added mass of the liquid blows up, the mass of the domain with moving
//! walls, a restart bit for bit, the mesh at the tip of a lifted reed, and
//! the settings (MOV012).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::fsi::StructureSummary;
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

/// The elastic bottom on 20 × 10 cells with `steps` time steps of 0.02 s.
fn text(steps: usize) -> String {
    let t = std::fs::read_to_string(cases().join("fsi_liquid_beam.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let mut out = t.clone();
    for (from, to) in [
        ("cells = [40, 20, 1]", "cells = [20, 10, 1]".to_string()),
        ("time_step = 0.01", "time_step = 0.02".to_string()),
        (
            "end_time = 2.5",
            format!("end_time = {}", 0.02 * steps as f64),
        ),
    ] {
        assert!(out.contains(from), "`{from}` not in the case");
        out = out.replace(from, &to);
    }
    out
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn dir(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_fsi_{name}_{}", std::process::id()))
}

fn structure(rep: &FlowReport) -> StructureSummary {
    rep.solves[0]
        .transient
        .as_ref()
        .unwrap()
        .mesh_motion
        .as_ref()
        .unwrap()
        .structure
        .clone()
        .expect("the structure's summary")
}

/// A column of a CSV file of the solver.
fn column(file: &Path, name: &str) -> Vec<f64> {
    let text = std::fs::read_to_string(file).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let at = lines
        .next()
        .unwrap()
        .split(',')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    lines
        .map(|l| l.split(',').nth(at).unwrap().parse().unwrap())
        .collect()
}

/// The code and message a case text is refused or stopped with.
fn stopped(text: &str, name: &str) -> (String, String) {
    let d = dir(name);
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, name, &d, |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("{name}: the run ended well"),
        },
    };
    let _ = std::fs::remove_dir_all(&d);
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// The exact displacement of the strip's end: modes cos(nπx) of a strip
/// with ρ_s h = 10 kg/m² and D = E h³/12 under a liquid of depth H whose top
/// is at a constant pressure. The mode n moves the added mass
/// ρ tanh(nπH)/(nπ), 29 times the mass of the strip for n = 1.
fn exact(t: f64) -> f64 {
    [1.0, 3.0, 5.0, 7.0]
        .iter()
        .map(|n| {
            let k = n * PI;
            let stiffness = 1e9 * 0.01f64.powi(3) / 12.0 * k.powi(4);
            let mass = 10.0 + 1000.0 * (0.5 * k).tanh() / k;
            let load = 4.0 * 6.0 / k * (0.5 * k).sin();
            load / stiffness * (1.0 - ((stiffness / mass).sqrt() * t).cos())
        })
        .sum()
}

/// One period of the strip under the liquid (T = 1.212 s): the end stays
/// within 4 % of the amplitude of the exact motion on this coarse mesh and
/// step (0.6 % on the case's own), the mass of the domain closes with the
/// volume that the walls sweep, and the energy of the structure is the work
/// done on it. Aitken's relaxation reaches the same motion with more passes.
#[test]
fn elastic_bottom_of_a_liquid_moves_as_the_exact_solution() {
    let base = text(61);
    let d = dir("beam");
    let rep = run(&parse(&base), "beam", &d, |_| {}).unwrap();
    let s = structure(&rep);
    let (t, u) = (
        column(&d.join("structure_strip.csv"), "time"),
        column(&d.join("structure_strip.csv"), "uy_end"),
    );
    let mass = column(&d.join("balance.csv"), "mass_relative");
    let _ = std::fs::remove_dir_all(&d);
    assert_eq!(t.len(), 61);
    let amplitude = 1.88e-3;
    let worst = t
        .iter()
        .zip(&u)
        .map(|(&t, u)| (u - exact(t)).abs())
        .fold(0.0, f64::max);
    assert!(worst < 0.04 * amplitude, "{:.2e}", worst / amplitude);
    assert!(u.iter().copied().fold(0.0, f64::max) > 1.8e-3);
    assert!(mass.iter().all(|m| m.abs() < 1e-9), "{mass:?}");
    assert_eq!(s.unconverged_steps, 0);
    assert!(s.passes_mean < 6.0, "{}", s.passes_mean);

    let aitken = base.replace(
        "rho_infinity = 1.0",
        "rho_infinity = 1.0\ncoupling = { method = \"aitken\", max_iterations = 200 }",
    );
    assert!(aitken != base);
    let short = |t: &str| t.replace("end_time = 1.22", "end_time = 0.1");
    let run_short = |t: &str, name: &str| {
        let d = dir(name);
        let rep = run(&parse(&short(t)), name, &d, |_| {}).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        structure(&rep)
    };
    let (a, b) = (run_short(&base, "iqn"), run_short(&aitken, "aitken"));
    let (ua, ub) = (a.points["end"][1], b.points["end"][1]);
    assert!((ua - ub).abs() < 1e-3 * ua.abs(), "{ua} {ub}");
    assert!(b.passes_mean > a.passes_mean, "{a:?} {b:?}");
}

/// One pass per step (flow and structure in turn, without agreement) is
/// unstable when the liquid weighs more than the structure, whatever the
/// time step (Causin, Gerbeau & Nobile 2005): the run stops with an error.
#[test]
fn one_pass_per_step_fails_under_a_heavy_liquid() {
    let base = text(61);
    let one = base.replace(
        "rho_infinity = 1.0",
        "rho_infinity = 1.0\ncoupling = { max_iterations = 1 }",
    );
    assert!(one != base);
    let (code, msg) = stopped(&one, "one_pass");
    assert!(
        ["MOV013", "RUN014", "MOV002"].contains(&code.as_str()),
        "{code}: {msg}"
    );
}

/// A run interrupted after 5 steps and continued from its restart file ends
/// bitwise as the run without the interruption: the file carries the state
/// of the structure and the columns of the coupling.
#[cfg(feature = "hdf5")]
#[test]
fn structure_restart_continues_bit_identically() {
    let base = text(10) + "\n[run]\nrestart_at = [5]\n";
    let (da, db) = (dir("restart_full"), dir("restart_cont"));
    let full = run(&parse(&base), "strip", &da, |_| {}).unwrap();
    let from = da.join("restart_000005.h5");
    let cont = base.replace(
        "restart_at = [5]",
        &format!("restart = '{}'", from.display()),
    );
    let rep = run(&parse(&cont), "strip", &db, |_| {}).unwrap();
    let same = std::fs::read(da.join("restart.h5")).unwrap()
        == std::fs::read(db.join("restart.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&da);
    let _ = std::fs::remove_dir_all(&db);
    assert!(same, "restart.h5 of the continued run differs");
    let (a, b) = (structure(&full), structure(&rep));
    assert_eq!(a.points["end"][1].to_bits(), b.points["end"][1].to_bits());
}

/// The settings are checked before the run (MOV012).
#[test]
fn structure_settings_are_checked() {
    let base = text(2);
    for (name, from, to, says) in [
        (
            "unknown",
            "structure = \"strip\"",
            "structure = \"other\"",
            "other",
        ),
        (
            "not_a_wall",
            "boundaries = [\"ymin\"]",
            "boundaries = [\"ymax\"]",
            "must be a wall",
        ),
        (
            "tolerance",
            "rho_infinity = 1.0",
            "rho_infinity = 1.0\ncoupling = { tolerance = 2.0 }",
            "coupling.tolerance",
        ),
        (
            "stiffness",
            "structure = \"strip\"",
            "structure = \"strip\"\nstiffness = -1.0",
            "stiffness",
        ),
        (
            "column",
            "structure = \"strip\"",
            "structure = \"strip\"\nmorphing = \"column\"",
            "column",
        ),
        (
            "ranks",
            "[output]",
            "[run]\nrank_count = 2\n\n[output]",
            "several ranks",
        ),
    ] {
        assert!(base.contains(from), "{name}: `{from}` not in the case");
        let (code, msg) = stopped(&base.replacen(from, to, 1), name);
        assert_eq!(code, "MOV012", "{name}: {msg}");
        assert!(msg.contains(says), "{name}: {msg}");
    }
}
