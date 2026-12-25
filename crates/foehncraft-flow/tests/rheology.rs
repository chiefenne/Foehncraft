//! Viscosity by shear rate, temperature and pressure (step 41, stage P1,
//! D550): `[materials.<name>.rheology]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_rheology_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn run_text(text: &str, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(&parse(text), name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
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

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thinning_fluid_takes_its_exact_slit_profile() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let rep = run_text(&t, "slit");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let o = rep.orders[0];
    assert!((1.8..=2.2).contains(&o), "observed order {o}");
    let e = rep.solves[0].errors.as_ref().unwrap();
    assert!(e.l2 < 0.02 && e.pressure_linf < 0.06, "{e:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thickening_fluid_takes_its_exact_slit_profile() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let t = t.replace("index = 0.5", "index = 1.5");
    let rep = run_text(&t, "thick");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let o = rep.orders[0];
    assert!((1.8..=2.2).contains(&o), "observed order {o}");
}

/// The law with n = 1 is a Newtonian fluid: the parabola of
/// poiseuille_hex.toml on the same mesh.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn the_index_one_is_newtonian() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let t = t.replace("index = 0.5", "index = 1.0");
    let law = run_text(&t, "newton");
    let n = with(
        &text("poiseuille_hex.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let plain = run_text(&n, "plain");
    let (a, b) = (
        law.solves[0].errors.as_ref().unwrap(),
        plain.solves[0].errors.as_ref().unwrap(),
    );
    assert!((a.l2 / b.l2 - 1.0).abs() < 0.05, "{a:?} against {b:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn friction_heats_a_thinning_fluid_as_the_exact_profile() {
    let t = with(
        &text("power_law_slit_heating.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let rep = run_text(&t, "heating");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let (_, o) = &rep.scalar_orders[0];
    assert!((1.8..=2.2).contains(&o[0]), "observed order {o:?}");
}

/// A thick fluid in time: ν Δt/Δx² is above a thousand, where Issa's
/// corrector diverged after forty steps; `auto` is the SIMPLEC form.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thick_fluid_runs_in_time() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let t = with(
        &t,
        "require_convergence = true",
        "require_convergence = false",
    );
    let t = with(&t, "relaxation = 0.97", "relaxation = 1.0");
    let t = t.replace("consistency = 0.1", "consistency = 100.0");
    let t = with(&t, "max = 10.0", "max = 1.0e4");
    let t = format!("{t}\n[time]\nscheme = \"bdf1\"\ntime_step = 0.05\nsteps = 200\n");
    let rep = run_text(&t, "in_time");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let e = rep.solves[0].errors.as_ref().unwrap();
    assert!(e.l2 < 0.01, "{e:?}");
}

#[test]
fn a_law_refuses_what_it_does_not_have() {
    let t = text("power_law_slit.toml");
    // a second viscosity
    let both = with(
        &t,
        "material = \"thinning\"",
        "material = \"thinning\"\nviscosity = 0.1",
    );
    assert_eq!(code(&both), "RHE001");
    // a key of another law
    let key = with(&t, "max = 10.0", "max = 10.0\nzero_shear = 3.0");
    assert_eq!(code(&key), "RHE001");
    // a turbulence model
    let turb = format!("{t}\n[turbulence]\nmodel = \"k-omega-sst\"\n");
    assert_eq!(code(&turb), "RHE002");
    // the coupled algorithm
    let coupled = with(&t, "[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    assert_eq!(code(&coupled), "RHE002");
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

/// A melt of the power law fills a slit under air (stage P2): the front
/// moves with the mean speed, the melt keeps the volume that came in (the
/// walls let the air out, no film stays), and the gate pressure rises with
/// the filled length by the exact gradient (two times, so that the part of
/// the front drops out: -3.3 % on these 8 cells across, -1.4 % on 12,
/// -0.8 % on 16).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_melt_fills_a_slit_at_its_exact_pressure() {
    let t = text("mould_filling_slit.toml");
    let t = with(&t, "cells = [160, 16, 1]", "cells = [80, 8, 1]");
    let (h, depth, u, dt) = (0.002, 0.001, 0.2_f64, 2.0e-4);
    let mut gate = Vec::new();
    for steps in [200_usize, 300] {
        let t = with(&t, "steps = 800 ", &format!("steps = {steps} "));
        let dir = out(&format!("filling_{steps}"));
        let rep = run(&parse(&t), "filling", &dir, |_| {}).unwrap();
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        // 2 mm of melt at the start
        let length = 0.002 + u * dt * steps as f64;
        let volume = last(&dir, "vof.csv", "volume");
        assert!(
            (volume / (length * h * depth) - 1.0).abs() < 1e-6,
            "volume of the melt {volume:.6e} m³ after {steps} steps"
        );
        // (the centre of the last cell that holds melt; cells of 0.5 mm)
        let front = last(&dir, "vof.csv", "x_max");
        assert!(
            (front - length).abs() < 5e-4,
            "front at {front:.5} m after {steps} steps"
        );
        gate.push(
            rep.solves[0]
                .boundaries
                .iter()
                .find(|b| b.name == "xmin")
                .unwrap()
                .mean_pressure,
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
    let (k, n) = (2000.0_f64, 0.5_f64);
    let exact = k * ((2.0 * n + 1.0) / n * u).powf(n) / (h / 2.0).powf(n + 1.0);
    let found = (gate[1] - gate[0]) / (u * dt * 100.0);
    assert!(
        (found / exact - 1.0).abs() < 0.05,
        "pressure gradient {found:.4e} Pa/m, exact {exact:.4e} Pa/m"
    );
}

/// What the law of a phase refuses.
#[test]
fn a_phase_law_refuses_what_it_does_not_have() {
    let t = text("mould_filling_slit.toml");
    let beside = with(
        &t,
        "name = \"melt\"\ndensity = 1000.0",
        "name = \"melt\"\ndensity = 1000.0\nviscosity = 100.0",
    );
    assert_eq!(code(&beside), "RHE001");
    let both = with(
        &t,
        "name = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5",
        "name = \"air\"\ndensity = 1.2\n[vof.phase.rheology]\nmodel = \"power_law\"\n\
         consistency = 1.0\nindex = 0.9",
    );
    assert_eq!(code(&both), "RHE002");
}
