//! The nuclei of cavitation in a flow run (step 36, CV7): `[nuclei]` in one
//! liquid, the hybrid with the vapour of `[two_fluid.cavitation]`, the
//! restart and the refusals.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_nuclei_{name}_{}", std::process::id()))
}

/// A column of a table of the run in `dir`.
fn column(dir: &Path, file: &str, name: &str) -> Vec<f64> {
    let text = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let c = head
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column {name} in {head:?}"));
    lines
        .map(|l| l.split(',').nth(c).unwrap().parse().unwrap())
        .collect()
}

fn last(dir: &Path, file: &str, name: &str) -> f64 {
    *column(dir, file, name).last().unwrap()
}

/// The cavitation box with `steps` steps, `density` bubbles per m³ and the
/// text `extra` at its end.
fn cavitation_box(steps: usize, density: &str, extra: &str) -> FlowCase {
    let text = std::fs::read_to_string(cases().join("two_fluid_cavitation_box.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace(
            "nuclei_density = 1.0e7",
            &format!("nuclei_density = {density}"),
        );
    let mut c = FlowCase::from_toml(&format!("{text}\n{extra}"), &cases()).unwrap();
    c.time.as_mut().unwrap().steps = Some(steps);
    c
}

const HYBRID: &str = "[nuclei]\nconcentration = 1.0e7\ndiameters = [1.0e-5]\n\
     surface_tension = 1.0e-4\nnuclei_per_parcel = 1.0e-5\n[nuclei.hybrid]\n";

/// The box opened at 1000 Pa: the parcels grow, go to the vapour phase at a
/// tenth of the cell and grow on there, as fast as the bubbles of the phase
/// with the same nuclei of its own, and no bubble is lost.
#[test]
fn the_hybrid_makes_the_vapour_of_its_nuclei() {
    let a = out("alone");
    run(&cavitation_box(60, "1.0e7", ""), "alone", &a, |_| {}).unwrap();
    let h = out("hybrid");
    run(&cavitation_box(60, "1.0e7", HYBRID), "hybrid", &h, |_| {}).unwrap();
    let released = last(&h, "nuclei.csv", "released");
    // 12.5 parcels in the box of 1.25·10⁻¹¹ m³
    assert!((released - 1.25e-4).abs() < 1.1e-5, "{released}");
    assert_eq!(last(&h, "nuclei.csv", "lost"), 0.0);
    let handed = last(&h, "nuclei.csv", "handed");
    let left = last(&h, "nuclei.csv", "escaped");
    assert!(
        handed > 0.8 * released && (handed + left - released).abs() < 1e-14,
        "handed {handed}, left {left} of {released}"
    );
    // the bubbles start larger, at the critical size of their gas, and then
    // grow at the same speed
    let grown = |dir: &Path| {
        let d = column(dir, "cavitation.csv", "bubble_diameter_max");
        d[59] - d[9]
    };
    let (d, e) = (grown(&h), grown(&a));
    assert!((d / e - 1.0).abs() < 1e-3, "growth {d} against {e}");
    // no vapour before the first bubble is large enough
    let v = column(&h, "cavitation.csv", "vapour_volume");
    assert_eq!(v[0], 0.0);
}

/// A restart in the middle, with parcels and vapour, continues the run.
#[test]
fn restart_keeps_the_nuclei() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let whole = out("whole");
    run(
        &cavitation_box(24, "1.0e9", HYBRID),
        "whole",
        &whole,
        |_| {},
    )
    .unwrap();
    let mut first = cavitation_box(12, "1.0e9", HYBRID);
    first.run.restart_final = true;
    let a = out("first");
    run(&first, "first", &a, |_| {}).unwrap();
    let mut second = cavitation_box(24, "1.0e9", HYBRID);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("second");
    run(&second, "second", &b, |_| {}).unwrap();
    for (file, name) in [
        ("nuclei.csv", "diameter_max"),
        ("nuclei.csv", "handed_volume"),
        ("nuclei.csv", "bubble_steps"),
        ("cavitation.csv", "vapour_volume"),
        ("cavitation.csv", "bubbles"),
    ] {
        let (x, y) = (last(&whole, file, name), last(&b, file, name));
        assert!(
            (x - y).abs() <= 1e-9 * x.abs().max(1e-300),
            "{name}: {x} against {y}"
        );
    }
}

fn channel(extra: &str) -> String {
    format!(
        "case_format = \"0.7\"\n[mesh.generate]\ntype = \"hex\"\ndimension = 2\n\
         upper = [0.01, 0.002, 0.001]\ncells = [20, 4, 1]\n\
         [fluid]\ndensity = 998.2\nviscosity = 1.0e-3\n\
         [boundary.xmin]\ntype = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]\n\
         [boundary.xmax]\ntype = \"static-pressure-outlet\"\npressure = 50000.0\n\
         [boundary.ymin]\ntype = \"slip-wall\"\n[boundary.ymax]\ntype = \"slip-wall\"\n\
         [boundary.zmin]\ntype = \"symmetry\"\n[boundary.zmax]\ntype = \"symmetry\"\n\
         [initial]\nvelocity = [1.0, 0.0, 0.0]\npressure = 50000.0\n\
         [solver]\nalgorithm = \"piso\"\n[verification]\nrequire_convergence = false\n\
         [time]\nscheme = \"bdf1\"\ntime_step = 2.0e-4\nsteps = 100\n{extra}"
    )
}

const NUCLEI: &str = "[nuclei]\nconcentration = 1.0e10\ndiameters = [2.0e-5]\n\
     surface_tension = 0.0728\nvapour_pressure = 2339.0\npaths = 3\n";

/// One liquid in a channel: the concentration stays, the nuclei have the
/// size at rest at the absolute pressure of 0.5 bar, the path file and the
/// parcel file are there.
#[test]
fn nuclei_ride_in_one_liquid() {
    let dir = out("channel");
    let case = FlowCase::from_toml(&channel(NUCLEI), &cases()).unwrap();
    run(&case, "channel", &dir, |_| {}).unwrap();
    // 200 nuclei in 2·10⁻⁸ m³, two box lengths passed
    let n = last(&dir, "nuclei.csv", "nuclei");
    assert!((n - 200.0).abs() < 20.0, "{n}");
    let released = last(&dir, "nuclei.csv", "released");
    assert!((released - 600.0).abs() <= 2.0, "{released}");
    // p_v + p_g0 (R₀/R)^{4.2} − 2σ/R = p with p_g0 = 101325 − 2339 + 2σ/R₀
    let r = 0.5 * last(&dir, "nuclei.csv", "diameter_max");
    let (r0, s) = (1e-5_f64, 2.0 * 0.0728);
    let at = 2339.0 + (101_325.0 - 2339.0 + s / r0) * (r0 / r).powf(4.2) - s / r;
    assert!((at - 5e4).abs() < 100.0, "{at}");
    let paths = std::fs::read_to_string(dir.join("nuclei_paths.csv")).unwrap();
    assert!(paths.starts_with("time,id,x,y,z,diameter,pressure,wall_speed\n"));
    assert!(paths.lines().count() > 3);
}

#[test]
fn refusals() {
    let code = |text: &str| match FlowCase::from_toml(text, &cases()) {
        Err(e) => diag::of_error(&e).code.to_string(),
        Ok(_) => panic!("the case was accepted:\n{text}"),
    };
    let good = channel(NUCLEI);
    assert!(FlowCase::from_toml(&good, &cases()).is_ok());
    assert_eq!(code(&good.replace("1.0e10", "0.0")), "NUC001");
    assert_eq!(
        code(&good.replace("vapour_pressure = 2339.0\n", "")),
        "NUC001"
    );
    assert_eq!(code(&format!("{good}[nuclei.hybrid]\n")), "NUC001");
    let cavity = format!("{NUCLEI}cavity_diameter = 1.0e-4\n[nuclei.hybrid]\n");
    assert_eq!(code(&channel(&cavity)), "NUC001");
    let steady = good
        .split("[time]")
        .next()
        .map(|a| format!("{a}{NUCLEI}"))
        .unwrap()
        .replace("piso", "simplec");
    assert_eq!(code(&steady), "NUC002");
    let mrf = format!("{good}[[mrf]]\naxis = [1.0, 0.0, 0.0]\nomega = 1.0\n");
    assert_eq!(code(&mrf), "NUC002");
}
