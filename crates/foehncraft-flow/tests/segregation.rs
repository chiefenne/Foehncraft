//! Macrosegregation, stage M2 of step 41: the solute that the melt of a
//! freezing alloy carries, docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_segregation_{name}_{}",
        std::process::id()
    ))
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

/// The columns of `segregation.csv`.
fn table(dir: &Path) -> Vec<Vec<f64>> {
    let text = std::fs::read_to_string(dir.join("segregation.csv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split(',').map(|v| v.trim().parse().unwrap()).collect())
        .collect()
}

/// A small ingot of lead and tin.
fn ingot(end: f64) -> String {
    let t = text("segregation_lead_tin.toml");
    let t = with(&t, "cells = [50, 30, 1]", "cells = [20, 12, 1]");
    let t = with(&t, "time_step = 0.1", "time_step = 0.5");
    with(&t, "end_time = 1300.0", &format!("end_time = {end:?}"))
}

/// The melt of the ingot moves the tin about and loses none of it.
#[test]
fn a_freezing_ingot_segregates_and_keeps_its_solute() {
    let dir = out("ingot");
    let case = FlowCase::from_toml(&ingot(100.0), &cases()).unwrap();
    run(&case, "ingot", &dir, |_| {}).unwrap();
    let rows = table(&dir);
    let _ = std::fs::remove_dir_all(&dir);
    // (time, step, mean, min, max, deviation: the last four)
    let at = |r: &Vec<f64>, k: usize| r[r.len() - 4 + k];
    let (first, last) = (rows.first().unwrap(), rows.last().unwrap());
    for r in &rows {
        assert!((at(r, 0) / 0.48 - 1.0).abs() < 1e-11, "{} kept", at(r, 0));
    }
    println!("segregation: {last:?}");
    assert!(at(last, 1) < 0.47 && at(last, 2) > 0.485, "{last:?}");
    assert!(at(last, 3) > at(first, 3));
}

/// A run that is continued from its restart file is that without a stop.
#[cfg(feature = "hdf5")]
#[test]
fn a_restart_keeps_the_solute() {
    let mut whole = FlowCase::from_toml(&ingot(40.0), &cases()).unwrap();
    whole.run.restart_final = true;
    let (a, b, c) = (out("whole"), out("half"), out("rest"));
    run(&whole, "ingot", &a, |_| {}).unwrap();
    let mut first = whole.clone();
    first.time.as_mut().unwrap().end_time = Some(20.0);
    run(&first, "ingot", &b, |_| {}).unwrap();
    let mut rest = whole.clone();
    rest.run.restart = Some(b.join("restart.h5"));
    run(&rest, "ingot", &c, |_| {}).unwrap();
    let of = |d: &Path| foehncraft_flow::restart::read(&d.join("restart.h5")).unwrap();
    let (x, y) = (of(&a), of(&c));
    for (p, q) in x.state.scalars.iter().zip(&y.state.scalars) {
        assert_eq!(p.name, q.name);
        assert!(p.phi == q.phi, "{} differs", p.name);
    }
    for d in [a, b, c] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// What does not fit is refused.
#[test]
fn segregation_refuses_what_it_does_not_have() {
    let code = |t: &str| {
        let e = match FlowCase::from_toml(t, &cases()) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &out("refused"), |_| {}).err().unwrap(),
        };
        diag::of_error(&e).code.to_string()
    };
    let base = ingot(1.0);
    for (a, b) in [
        ("initial = 0.48,", "initial = 0.0,"),
        ("path = \"lever\"\n", ""),
    ] {
        assert_eq!(code(&with(&base, a, b)), "MEL001", "{a} -> {b}");
    }
}
