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
