//! The orientation of short fibres (step 41, stage P6, D566): `[fibres]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::fibres::{FibresSection, Law};
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_fibres_{name}_{}", std::process::id()))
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

/// Fibres that enter a uniform shear flow in all directions: at the outlet
/// a fibre at the height y has been sheared for L/u(y), and the mean
/// orientation that the flow carries out is the mean of the law at those
/// times, weighted with u.
#[test]
fn a_shear_flow_carries_out_the_orientation_of_its_streamlines() {
    let t = text("fibres_shear_flow.toml");
    let dir = out("shear");
    let case = FlowCase::from_toml(&t, &cases()).unwrap();
    let rep = run(&case, "shear", &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let law = Law::new(&FibresSection {
        interaction: Some(0.01),
        ..Default::default()
    })
    .unwrap();
    // u = 0.05 + 10 y over 20 cells of 0.5 mm, 40 mm long
    let (rate, length, rows) = (10.0, 0.040, 20);
    let mut l = [[0.0; 3]; 3];
    l[0][1] = rate;
    let third = 1.0 / 3.0;
    let (mut flow, mut exact) = (0.0, [0.0; 6]);
    for j in 0..rows {
        let u = 0.05 + rate * (f64::from(j) + 0.5) * 0.0005;
        let mut a = [third, third, third, 0.0, 0.0, 0.0];
        let steps = 400;
        for _ in 0..steps {
            a = law.after(&a, &l, length / u / f64::from(steps));
        }
        flow += u;
        for (e, a) in exact.iter_mut().zip(a) {
            *e += u * a;
        }
    }
    let scalars = &rep.solves[0].scalars;
    let found = |name: &str, boundary: &str| -> f64 {
        scalars
            .iter()
            .find(|s| s.name == name)
            .and_then(|s| s.boundaries.iter().find(|b| b.boundary == boundary))
            .and_then(|b| b.mixed_mean)
            .unwrap_or_else(|| panic!("no mixed mean of {name} at {boundary}"))
    };
    for (i, name) in foehncraft_flow::fibres::SCALARS.iter().enumerate() {
        let (got, want) = (found(name, "xmax"), exact[i] / flow);
        assert!((got - want).abs() < 0.01, "{name}: {got} {want}");
        // what comes in has no direction
        let inlet = if i < 3 { third } else { 0.0 };
        assert!((found(name, "xmin") - inlet).abs() < 1e-12, "{name}");
    }
    // most of what leaves lies along the flow, and the trace is kept
    assert!(found("fibre_xx", "xmax") > 0.75);
    let trace: f64 = ["fibre_xx", "fibre_yy", "fibre_zz"]
        .iter()
        .map(|n| found(n, "xmax"))
        .sum();
    assert!((trace - 1.0).abs() < 1e-9, "{trace}");
    // no component leaves what an orientation can be
    for s in scalars.iter().filter(|s| s.name.starts_with("fibre_")) {
        assert!(
            s.min > -0.51 && s.max < 1.0 + 1e-9,
            "{} {} {}",
            s.name,
            s.min,
            s.max
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn fibres_refuse_what_they_cannot_do() {
    let t = text("fibres_shear_flow.toml");
    for (a, b, c) in [
        ("interaction = 0.01", "interaction = -0.01", "FIB001"),
        ("interaction = 0.01", "aspect_ratio = 20.0", "FIB001"),
        (
            "interaction = 0.01",
            "interaction = 0.01\naspect_ratio = 1.0",
            "FIB001",
        ),
        (
            "interaction = 0.01",
            "interaction = 0.01\ninitial = [0.5, 0.5, 0.5, 0.0, 0.0, 0.0]",
            "FIB001",
        ),
        (
            "[time]\nscheme = \"bdf1\"\ntime_step = 2.5e-3\nend_time = 1.2",
            "",
            "FIB002",
        ),
    ] {
        assert_eq!(code(&with(&t, a, b)), c, "{b}");
    }
}
