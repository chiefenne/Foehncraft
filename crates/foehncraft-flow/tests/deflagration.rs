//! A premixed hydrogen deflagration by its burning speed on the all-speed
//! form (relief valve plan, stage RV4): the closed box of
//! hydrogen_deflagration_closed_box.toml on a coarse mesh for a few steps.
//! The start pressure given as an expression holds in a closed volume, the
//! flame burns hydrogen at the front without drawing it below zero, and the
//! keys are checked.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

/// The closed box on 20 x 20 cells for `steps` steps of 50 µs.
fn text(steps: usize) -> String {
    std::fs::read_to_string(cases().join("hydrogen_deflagration_closed_box.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace("cells = [50, 50, 1]", "cells = [20, 20, 1]")
        .replace(
            "end_time = 0.12",
            &format!("end_time = {:e}", steps as f64 * 5e-5),
        )
        .replace(
            "fields_times = [0.02, 0.035, 0.05, 0.065, 0.08]",
            "fields_times = []",
        )
}

fn dir(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_deflagration_{name}_{}",
        std::process::id()
    ))
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let d = dir(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let rep = run(&case, name, &d, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&d);
    rep
}

#[test]
fn a_closed_box_starts_at_its_given_pressure_and_burns_at_the_front() {
    let rep = run_case(&text(40), "front");
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    // `[initial] pressure = "p0"` = 1 bar, not the operating 1.01325 bar;
    // (its lowest value stays below the operating one); the burning
    // raises it by about 1 % in 2 ms
    assert!(
        c.pressure_min > 0.999e5 && c.pressure_min < 1.005e5 && c.pressure_max < 1.03e5,
        "pressure [{}, {}]",
        c.pressure_min,
        c.pressure_max
    );
    let h2 = s.scalars.iter().find(|x| x.name == "Y_H2").unwrap();
    let h2o = s.scalars.iter().find(|x| x.name == "Y_H2O").unwrap();
    assert!(h2.min > -1e-4, "fuel overdrawn: {}", h2.min);
    assert!(h2o.max > 0.15, "the kernel burnt: {}", h2o.max);
    assert!(
        c.pressure_max > 1.0001e5,
        "no heat released: {}",
        c.pressure_max
    );
}

#[test]
fn deflagration_keys_are_checked() {
    let base = text(1);
    for (from, to, word) in [
        (
            "interaction = \"flame-speed\"",
            "interaction = \"laminar\"",
            "belongs to interaction = \"flame-speed\"",
        ),
        (
            "laminar_speed = 1.0 ",
            "laminar_speed = -1.0 ",
            "laminar_speed",
        ),
        (
            "leading_point = 1.5 ",
            "leading_point = 0.5 ",
            "leading_point",
        ),
        (
            "names = [\"H2\", \"O2\", \"H2O\", \"N2\"]",
            "names = [\"H2\", \"O2\", \"N2\"]",
            "H2O",
        ),
    ] {
        assert!(base.contains(from), "{from}");
        let t = base.replace(from, to);
        let msg = match FlowCase::from_toml(&t, &cases()) {
            Err(e) => format!("{e:#}"),
            Ok(c) => match run(&c, "keys", &dir("keys"), |_| {}) {
                Err(e) => format!("{e:#}"),
                Ok(_) => String::new(),
            },
        };
        let _ = std::fs::remove_dir_all(dir("keys"));
        assert!(msg.contains(word), "{to}: {msg}");
    }
}
