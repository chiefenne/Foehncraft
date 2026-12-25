//! A melt that crystallises by its cooling rate (step 41, stage P4, D560):
//! `[vof.phase.crystallisation]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_crystallisation_{name}_{}",
        std::process::id()
    ))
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

/// The run of a case text and the law of its phase; the folder is the
/// caller's to remove.
fn ran(text: &str, name: &str) -> (PathBuf, foehncraft_flow::crystallisation::Law) {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let (_, law) = foehncraft_flow::crystallisation::phase(&case)
        .unwrap()
        .unwrap();
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    (dir, law)
}

/// At a constant temperature the crystallinity is the Avrami curve
/// 1 − exp(−(K t)ⁿ).
#[test]
fn a_melt_at_a_constant_temperature_follows_avramis_curve() {
    let t = with(
        &text("crystallisation_isothermal.toml"),
        "steps = 1000",
        "steps = 300",
    );
    let (dir, law) = ran(&t, "isothermal");
    let (time, found) = (
        last(&dir, "probes.csv", "time"),
        last(&dir, "probes.csv", "centre_crystallinity"),
    );
    let exact = law.relative(law.rate(400.0) * time);
    assert!((time - 6.0).abs() < 1e-9 && exact > 0.3 && exact < 0.6);
    assert!((found / exact - 1.0).abs() < 1e-6, "{found} vs {exact}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// An insulated melt warms by X∞ ΔH / c_p times the share that has
/// crystallised: 50 K per unit of the mass share of crystal here.
#[test]
fn an_insulated_melt_warms_by_the_heat_of_its_crystals() {
    let t = with(
        &text("crystallisation_insulated.toml"),
        "steps = 1500",
        "steps = 200",
    );
    let (dir, _) = ran(&t, "insulated");
    let (warm, crystal) = (
        last(&dir, "probes.csv", "centre_T") - 380.0,
        last(&dir, "probes.csv", "centre_crystallinity"),
    );
    assert!(crystal > 0.3 && crystal < 0.5, "{crystal}");
    assert!((warm - 50.0 * crystal).abs() < 2e-3, "{warm} K, {crystal}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A melt cooled at a constant rate has the crystallinity of the integral
/// of K over its ramp. 6000 K/min: the polypropylene of the case gets to
/// a few per cent.
#[test]
fn a_melt_cooled_at_a_constant_rate_follows_the_integral_of_its_rate() {
    let t = text("crystallisation_cooling.toml");
    let t = with(&t, "source = -6.3e5", "source = -1.89e8");
    let t = with(&t, "time_step = 0.3", "time_step = 0.001");
    let (dir, law) = ran(&t, "cooled");
    let (end, found) = (
        last(&dir, "probes.csv", "centre_T"),
        last(&dir, "probes.csv", "centre_crystallinity"),
    );
    assert!((end - 303.15).abs() < 1e-6, "{end}");
    // the trapezoid rule on steps of 0.001 K
    let (n, q) = (180_000, 100.0);
    let h = 180.0 / f64::from(n);
    let theta: f64 = (0..n)
        .map(|i| {
            let a = 483.15 - h * f64::from(i);
            0.5 * (law.rate(a) + law.rate(a - h)) * h / q
        })
        .sum();
    let exact = law.relative(theta);
    assert!(exact > 0.01 && exact < 0.1, "{exact}");
    assert!((found / exact - 1.0).abs() < 0.01, "{found} vs {exact}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_crystallisation_table_refuses_what_it_does_not_have() {
    let t = text("crystallisation_insulated.toml");
    let none = with(&t, "exponent = 3.0", "exponent = 0.5");
    assert_eq!(code(&none), "CRY001");
    let other = with(&t, "exponent = 3.0", "exponent = 3.0\nhalf_width = 20.0");
    assert_eq!(code(&other), "CRY001");
    let cold = with(&t, "[energy]\ninitial = 380.0", "");
    assert_eq!(code(&cold), "CRY002");
    let both = with(
        &t,
        "conductivity = 0.026\n\n[[vof.region]]",
        "conductivity = 0.026\n[vof.phase.crystallisation]\nmodel = \"gaussian\"\n\
         exponent = 2.0\nrate = 1.0\npeak_temperature = 350.0\nhalf_width = 40.0\n\n\
         [[vof.region]]",
    );
    assert_eq!(code(&both), "CRY002");
}
