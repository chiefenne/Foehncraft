//! A resin that cures (step 41, stage P7): `[vof.phase.cure]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_cure_{name}_{}", std::process::id()))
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

/// The column `column` of the table `file` of a run.
fn column(dir: &Path, file: &str, column: &str) -> Vec<f64> {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap();
    lines
        .map(|row| row.split(',').nth(k).unwrap().parse().unwrap())
        .collect()
}

/// The run of a case text and the law of its phase; the folder is the
/// caller's to remove.
fn ran(text: &str, name: &str) -> (PathBuf, foehncraft_flow::cure::Law) {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let (_, law) = foehncraft_flow::cure::phase(&case).unwrap().unwrap();
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    (dir, law)
}

/// At a constant temperature the cure with m = n = 1 is the logistic
/// curve k₁ (e^{(k₁+k₂) t} − 1)/(k₂ + k₁ e^{(k₁+k₂) t}).
#[test]
fn a_resin_at_a_constant_temperature_follows_the_exact_cure_curve() {
    let t = with(&text("cure_isothermal.toml"), "steps = 1000", "steps = 400");
    let (dir, law) = ran(&t, "isothermal");
    let [k1, k2] = law.rates(400.0);
    let (time, found) = (
        column(&dir, "probes.csv", "time"),
        column(&dir, "probes.csv", "centre_cure"),
    );
    let mut worst = 0.0_f64;
    for (t, a) in time.iter().zip(&found) {
        let e = ((k1 + k2) * t).exp();
        worst = worst.max((a - k1 * (e - 1.0) / (k2 + k1 * e)).abs());
    }
    let end = found.last().copied().unwrap_or(0.0);
    assert!(end > 0.5 && end < 0.8, "half way and more at 40 s: {end}");
    assert!(worst < 1e-8, "distance to the curve: {worst:e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// An insulated resin warms by ΔH / c_p times its cure: 100 K for the
/// whole cure here. The heat of a step enters the next one, so the
/// temperature of a step goes with the cure of the step before.
#[test]
fn an_insulated_resin_warms_by_the_heat_of_its_cure() {
    let t = with(&text("cure_insulated.toml"), "steps = 4000", "steps = 1500");
    let (dir, _) = ran(&t, "insulated");
    let (warm, cure) = (
        column(&dir, "probes.csv", "centre_T"),
        column(&dir, "probes.csv", "centre_cure"),
    );
    let n = cure.len();
    assert_eq!(n, 1500, "a row per step");
    assert!(cure[n - 1] > 0.99, "cured at 75 s: {}", cure[n - 1]);
    let mut worst = 0.0_f64;
    for i in 1..n {
        worst = worst.max((warm[i] - 380.0 - 100.0 * cure[i - 1]).abs());
    }
    assert!(
        worst < 1e-6,
        "temperature against the heat of the cure: {worst:e} K"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Rubber does nothing for its induction time and then cures.
#[test]
fn rubber_cures_after_its_induction_time() {
    let t = with(
        &text("rubber_scorch_isothermal.toml"),
        "steps = 600",
        "steps = 300",
    );
    let (dir, law) = ran(&t, "scorch");
    let wait = law.induction_time(440.0);
    assert!((wait - 13.27).abs() < 0.05, "{wait} s");
    let (time, found) = (
        column(&dir, "probes.csv", "time"),
        column(&dir, "probes.csv", "centre_cure"),
    );
    let mut worst = 0.0_f64;
    for (t, a) in time.iter().zip(&found) {
        let exact = if *t > wait {
            1.0 - (-0.05 * (t - wait)).exp()
        } else {
            0.0
        };
        worst = worst.max((a - exact).abs());
    }
    assert!(found.last().copied().unwrap_or(0.0) > 0.5);
    assert!(worst < 1e-8, "distance to the curve: {worst:e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// What a cure table lacks and what it does not work with.
#[test]
fn a_cure_table_refuses_what_it_does_not_have() {
    let t = text("cure_isothermal.toml");
    let none = with(&t, "rate = 6.0e3", "rate = -6.0e3");
    assert_eq!(code(&none), "CUR001");
    let gel = with(&t, "exponent_n = 1.0", "exponent_n = 1.0\ngel = 0.6");
    assert_eq!(code(&gel), "CUR001");
    let cold = with(&t, "[energy]\ninitial = 400.0\n", "");
    let cold = cold
        .lines()
        .filter(|l| !l.contains(".energy]") && !l.starts_with("temperature = "))
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(code(&cold), "CUR002");
    let twice = with(
        &t,
        "conductivity = 0.026\n\n[[vof.region]]",
        "conductivity = 0.026\n[vof.phase.cure]\nrate = 1.0\n\n[[vof.region]]",
    );
    assert_eq!(code(&twice), "CUR002");
}
