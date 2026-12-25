//! Models per fluid region (D194, MF1, stage MF-C): a laminar region beside
//! a turbulent one, and a turbulent Prandtl number per region (REG011).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::scalar::ScalarBoundarySummary;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_region_models_{name}_{}",
        std::process::id()
    ))
}

/// Two channels of height 2 (the region `lower`) and 4 (`upper`) on the two
/// sides of a plate whose ends are held at 330 K and that conducts so well
/// that it has this temperature everywhere: the two fluids share nothing
/// but the run, so each one must come out as in a run of one model.
fn text(turbulence: &str, lower: &str, upper: &str) -> String {
    format!(
        r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [30.0, 7.0, 1.0]
cells = [30, 28, 1]
split = [
  {{ boundary = "xmin", axis = "y", at = 3.0, name = "upper_out" }},
  {{ boundary = "xmin", axis = "y", at = 2.0, name = "plate_left" }},
  {{ boundary = "xmax", axis = "y", at = 3.0, name = "upper_in" }},
  {{ boundary = "xmax", axis = "y", at = 2.0, name = "plate_right" }},
]
zones = [
  {{ name = "lower", lower = [0.0, 0.0, 0.0], upper = [30.0, 2.0, 1.0] }},
  {{ name = "plate", lower = [0.0, 2.0, 0.0], upper = [30.0, 3.0, 1.0] }},
  {{ name = "upper", lower = [0.0, 3.0, 0.0], upper = [30.0, 7.0, 1.0] }},
]

[fluid]
density = 1.0
viscosity = 2.0e-4
specific_heat = 1000.0
conductivity = 0.28
pressure_values = "gauge"

[materials.thin-oil]
kind = "liquid"
density = 2.0
viscosity = 0.004
specific_heat = 500.0
conductivity = 1.0

[materials.conductor]
kind = "solid"
density = 1000.0
specific_heat = 100.0
conductivity = 1e9

{turbulence}

[regions.lower]
kind = "fluid"
zones = ["lower"]
material = "thin-oil"
{lower}

[regions.upper]
kind = "fluid"
zones = ["upper"]
{upper}

[regions.plate]
kind = "solid"
zones = ["plate"]
material = "conductor"

[regions.lower.initial]
velocity = [1.0, 0.0, 0.0]
[regions.upper.initial]
velocity = [-1.0, 0.0, 0.0]

[energy]
initial = 300.0
temperature_dependent = false

[boundary.xmin]
type = "velocity-inlet"
velocity = ["1.5*y*(2 - y)", "0", "0"]
[boundary.xmin.energy]
temperature = 300.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.upper_in]
type = "velocity-inlet"
velocity = [-1.0, 0.0, 0.0]
turbulence_intensity = 0.05
viscosity_ratio = 10.0
[boundary.upper_in.energy]
temperature = 300.0
[boundary.upper_out]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.plate_left]
type = "wall"
[boundary.plate_left.energy]
temperature = 330.0
[boundary.plate_right]
type = "wall"
[boundary.plate_right.energy]
temperature = 330.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
tolerance = 1e-9
max_iterations = 3000

[solver.energy]
tolerance = 1e-10
"#
    )
}

fn case_of(text: &str) -> anyhow::Result<FlowCase> {
    FlowCase::from_toml(text, Path::new("."))
}

fn solved(text: &str, name: &str) -> FlowReport {
    let dir = out(name);
    let r = run(&case_of(text).unwrap(), name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(r.solves[0].converged, "{name} did not converge");
    r
}

/// The code a case text is refused with.
fn refused(text: &str) -> (String, String) {
    let e = match case_of(text) {
        Err(e) => e,
        Ok(c) => match run(&c, "refused", &out("refused"), |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// Mean pressure and heat of a boundary.
fn at(r: &FlowReport, name: &str) -> (f64, f64) {
    let s = &r.solves[0];
    let p = s
        .boundaries
        .iter()
        .find(|b| b.name == name)
        .unwrap()
        .mean_pressure;
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let b: &ScalarBoundarySummary = t.boundaries.iter().find(|b| b.boundary == name).unwrap();
    (p, b.mixed_mean.unwrap_or(b.mean))
}

fn same(a: (f64, f64), b: (f64, f64), tol: (f64, f64), what: &str) {
    assert!((a.0 - b.0).abs() < tol.0, "{what}: p {a:?} {b:?}");
    assert!((a.1 - b.1).abs() < tol.1, "{what}: T {a:?} {b:?}");
}

/// The lower fluid laminar, the upper one with a model: each comes out as
/// in the run where every region has that model. The laminar one up to an
/// end effect: a case with a turbulence model has the transposed part of the
/// stress, which is zero in the equations of a constant viscosity but not on
/// the coarse cells at the inlet and the outlet (0.006 Pa here; the pressure
/// gradient in the channel is the same to eight digits).
fn pair(model: &str, name: &str) {
    let turb = format!("[turbulence]\nmodel = \"{model}\"");
    let mixed = solved(
        &text(&turb, "turbulence = \"laminar\"", ""),
        &format!("{name}_mixed"),
    );
    // (the same laminar run for every model)
    static LAMINAR: std::sync::OnceLock<FlowReport> = std::sync::OnceLock::new();
    let laminar = LAMINAR.get_or_init(|| {
        let still = "turbulence_intensity = 0.05\nviscosity_ratio = 10.0\n";
        solved(&text("", "", "").replace(still, ""), "laminar")
    });
    let turbulent = solved(&text(&turb, "", ""), &format!("{name}_turbulent"));
    // the pressure at the inlets (the outlets are at 0), T at the outlets
    let row = |r: &FlowReport, i: &str, o: &str| (at(r, i).0, at(r, o).1);
    let lower = |r: &FlowReport| row(r, "xmin", "xmax");
    let upper = |r: &FlowReport| row(r, "upper_in", "upper_out");
    same(
        lower(&mixed),
        lower(laminar),
        (0.01, 0.004),
        "the laminar region",
    );
    same(
        upper(&mixed),
        upper(&turbulent),
        (1e-7, 1e-5),
        "the turbulent region",
    );
    // and the models differ, so that the comparison says something
    for side in [&lower as &dyn Fn(&FlowReport) -> (f64, f64), &upper] {
        let (l, t) = (side(laminar).0, side(&turbulent).0);
        assert!(
            (t / l - 1.0).abs() > 0.1,
            "one pressure drop with both models: {l} {t}"
        );
    }
}

#[test]
fn laminar_region_beside_sst_equals_the_single_model_runs() {
    pair("k-omega-sst", "sst");
}

#[test]
fn laminar_region_beside_k_epsilon_equals_the_single_model_runs() {
    pair("k-epsilon", "keps");
}

#[test]
fn laminar_region_beside_zeta_f_equals_the_single_model_runs() {
    pair("k-epsilon-zeta-f", "zetaf");
}

/// Pr_t of one region: the region with it comes out as in the run with
/// this Pr_t everywhere, the other one as with the default.
#[test]
fn turbulent_prandtl_number_per_region() {
    let turb = "[turbulence]\nmodel = \"k-omega-sst\"";
    let own = solved(&text(turb, "", "turbulent_prandtl = 1.5"), "prt_own");
    let all = solved(
        &text(turb, "", "").replace("[energy]\n", "[energy]\nturbulent_prandtl = 1.5\n"),
        "prt_all",
    );
    let default = solved(&text(turb, "", ""), "prt_default");
    let t = |r: &FlowReport, n: &str| at(r, n).1;
    assert!((t(&own, "upper_out") - t(&all, "upper_out")).abs() < 1e-5);
    assert!((t(&own, "xmax") - t(&default, "xmax")).abs() < 1e-5);
    let change = (t(&own, "upper_out") - t(&default, "upper_out")).abs();
    assert!(change > 0.02, "the Pr_t changes nothing: {change} K");
}

/// REG011: what a region's models cannot be.
#[test]
fn wrong_region_models_are_refused() {
    let sst = "[turbulence]\nmodel = \"k-omega-sst\"";
    for (t, word) in [
        (
            text(sst, "turbulence = \"k-epsilon\"", ""),
            "one turbulence model",
        ),
        (text(sst, "turbulent_prandtl = 0.0", ""), "must be > 0"),
        (
            text(sst, "", "").replace(
                "material = \"conductor\"",
                "material = \"conductor\"\nturbulence = \"laminar\"",
            ),
            "fluid region",
        ),
        (
            text(sst, "turbulence = \"laminar\"", "").replace(
                "[regions.lower.initial]",
                "[regions.lower.initial]\nk = 0.1\nomega = 1.0",
            ),
            "no start values",
        ),
        // one fluid in two regions, one of them laminar
        (
            text(sst, "turbulence = \"laminar\"", "")
                .replace("material = \"thin-oil\"\n", "")
                .replace(
                    "[regions.plate]\nkind = \"solid\"",
                    "[regions.plate]\nkind = \"fluid\"",
                )
                .replace("material = \"conductor\"\n", ""),
            "shares faces",
        ),
    ] {
        let (code, msg) = refused(&t);
        assert_eq!(code, "REG011", "{msg}");
        assert!(msg.contains(word), "{msg}");
    }
}
