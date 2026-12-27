//! Continuous casting, stage M5 of step 41: the front that stands still in
//! a strand that moves, against its exact solution,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn text() -> String {
    std::fs::read_to_string(cases().join("strand_front_exact.toml"))
        .unwrap()
        .replace("\r\n", "\n")
}

fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

fn go(text: &str, name: &str) -> FlowReport {
    let dir = std::env::temp_dir().join(format!("foehncraft_strand_{name}_{}", std::process::id()));
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let r = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    r
}

/// The error of the temperature (K) falls with the mesh, also where the strand
/// crosses two cells in a step, and the latent heat
/// that the solid leaves behind is in the accounts of every step.
#[test]
fn the_front_stands_where_the_exact_solution_says() {
    let mut e = Vec::new();
    for n in [50, 200] {
        let t = with(
            &text(),
            "cells = [200, 1, 1]",
            &format!("cells = [{n}, 1, 1]"),
        );
        let r = go(
            &with(&t, "time_step = 0.5", "time_step = 2.0"),
            &format!("n{n}"),
        );
        let h = r.solves[0].transient.as_ref().unwrap();
        assert!(h.heat_relative_max.unwrap() < 1e-7, "{h:?}");
        e.push(r.solves[0].scalars[0].l2.unwrap());
    }
    println!("{e:?}");
    assert!(e[1] < 4.7 && e[1] < 0.7 * e[0], "{e:?}");
}

/// A strand needs a melt that freezes, and nothing it does not work with.
#[test]
fn a_strand_refuses_what_it_does_not_have() {
    let code = |t: &str| {
        let e = match FlowCase::from_toml(t, &cases()) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &std::env::temp_dir(), |_| {})
                .err()
                .unwrap(),
        };
        diag::of_error(&e).code.to_string()
    };
    let base = text();
    let on = "strand_velocity = [0.001, 0.0, 0.0]";
    for more in ["front = \"sharp\"", "[energy.melting.casting]"] {
        let t = with(&base, on, &format!("{on}\n{more}"));
        assert_eq!(code(&t), "MEL002", "{more}");
    }
}
