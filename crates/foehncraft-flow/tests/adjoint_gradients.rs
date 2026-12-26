//! The derivatives of the adjoint (L17 stage A1, `adjoint.solve`,
//! `gradient.check`) on small flows with every objective and kind of
//! parameter: against the tangent solve, a full solve in complex numbers
//! and finite differences (the ladder D222), and once against runs of the
//! flow solver itself.

use foehncraft_flow::adjoint::run::{self, CheckReport, Host, Request};
use foehncraft_flow::case::FlowCase;
use foehncraft_flow::session::Session;
use std::path::Path;

fn read(text: &str, sets: &[String]) -> anyhow::Result<FlowCase> {
    FlowCase::from_toml_with(text, Path::new("."), sets)
}

fn with<R>(text: &str, f: impl FnOnce(&Request, &mut Host) -> R) -> R {
    let table: toml::Table = toml::from_str(text).unwrap();
    f(
        &Request::default(),
        &mut Host {
            read: &|sets| read(text, sets),
            table: &table,
            log: &mut |l| println!("{l}"),
            stop: &|| None,
        },
    )
}

/// Runs the check and asks for `exact` between adjoint, tangent and complex
/// step.
fn check(text: &str, exact: f64) -> CheckReport {
    let r = with(text, run::check).unwrap();
    assert!(r.passed, "{:#?}", r.comparisons);
    assert!(
        r.max_error < exact,
        "{:e}: {:#?}",
        r.max_error,
        r.comparisons
    );
    r
}

/// A duct with a side wall that moves, an inlet profile of constants, every
/// kind of objective; blunt linear-upwind scheme without a limiter.
const DUCT: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
upper = [2.0, 1.0, 0.5]
cells = [14, 9, 5]
perturb = 0.2
split = [
  { boundary = "ymin", axis = "x", at = 1.0, name = "belt" },
]
[constants]
speed = 0.8
[fluid]
density = 1.2
viscosity = 0.02
pressure_values = "gauge"
[initial]
velocity = [0.5, 0.0, 0.0]
[boundary.xmin]
type = "velocity-inlet"
velocity = ["speed * 4 * y * (1 - y)", 0.0, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.5
[boundary.ymin]
type = "wall"
[boundary.belt]
type = "wall"
velocity = [0.3, 0.0, 0.1]
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "wall"
[boundary.zmax]
type = "symmetry"
[output.reference]
velocity = 1.0
[[monitor]]
name = "p_in"
quantity = "mass_average"
boundaries = ["xmin"]
field = "pressure"
[[monitor]]
name = "p_out"
quantity = "area_average"
boundaries = ["xmax"]
field = "pressure"
[[monitor]]
name = "flow"
quantity = "mass_flow"
boundaries = ["xmax"]
[[monitor]]
name = "power"
expression = "flow * (p_in - p_out) / 1.2 + 0.1 * speed^2 + max(flow, 0)^1.5"
[[monitor]]
name = "drag"
quantity = "force"
boundaries = ["ymax", "ymin", "belt"]
parts = true
[[monitor]]
name = "cd"
quantity = "coefficient"
of = "drag"
direction = [1.0, 0.2, 0.0]
area = 0.5
[[monitor]]
name = "twist"
quantity = "torque"
boundaries = ["belt", "zmin"]
axis = [0.0, 1.0, 1.0]
origin = [1.0, 0.5, 0.0]
[[monitor]]
name = "outlet_speed"
quantity = "mass_average"
boundaries = ["xmax"]
field = "speed"
[solver]
algorithm = "coupled"
tolerance = 1e-6
max_iterations = 400
[adjoint]
objectives = ["power", "drag.viscous_x", "cd", "twist", "outlet_speed"]
parameters = [
  "constants.speed", "fluid.viscosity", "fluid.density",
  "boundary.xmax.pressure", "boundary.belt.velocity[2]",
]
tolerance = 1e-10
"#;

#[test]
fn duct_with_every_kind_of_objective() {
    let r = check(DUCT, 1e-8);
    assert_eq!(r.comparisons.len(), 25);
    // the outlet pressure lifts the pressure everywhere and changes no flow
    let c = r
        .comparisons
        .iter()
        .find(|c| c.objective == "outlet_speed" && c.parameter == "boundary.xmax.pressure")
        .unwrap();
    assert!(c.adjoint.abs() < 1e-10, "{:e}", c.adjoint);
}

/// The driven cavity on polygons: no pressure boundary, the limiter on.
const CAVITY: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "poly"
dimension = 2
upper = [1.0, 1.0, 0.1]
cells = [16, 16, 1]
[fluid]
density = 1.0
viscosity = 0.01
pressure_values = "gauge"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[pressure]
reference_value = 0.25
[[monitor]]
name = "lid"
quantity = "force"
boundaries = ["ymax"]
[solver]
algorithm = "coupled"
tolerance = 1e-6
max_iterations = 400
[solver.momentum]
scheme = "linear-upwind"
limiter = "venkatakrishnan"
[adjoint]
objectives = ["lid.x", "lid.y"]
parameters = ["boundary.ymax.velocity[0]", "fluid.viscosity", "pressure.reference_value"]
tolerance = 1e-10
"#;

#[test]
fn limited_cavity_on_polygons() {
    let r = check(CAVITY, 1e-7);
    // the lid carries the reference pressure times its area
    let c = r
        .comparisons
        .iter()
        .find(|c| c.objective == "lid.y" && c.parameter == "pressure.reference_value")
        .unwrap();
    assert!((c.adjoint - 0.1).abs() < 1e-9, "{:e}", c.adjoint);
}

/// A cylinder of a penalised body (the Brinkman sink of the topology
/// search) between slip walls, driven by a body force and a total pressure.
const BODY: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [3.0, 1.0, 0.1]
cells = [36, 12, 1]
[flow]
body_force = [0.02, 0.0, 0.0]
[fluid]
density = 1.0
viscosity = 0.02
pressure_values = "gauge"
[initial]
velocity = [0.5, 0.0, 0.0]
[boundary.xmin]
type = "total-pressure-inlet"
total_pressure = 0.4
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "slip-wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[immersed]
permeability = 1e-3
[[immersed.body]]
name = "post"
shape = "cylinder"
centre = [1.0, 0.45, 0.0]
axis = [0.0, 0.0, 1.0]
radius = 0.2
[[monitor]]
name = "flow"
quantity = "mass_flow"
boundaries = ["xmax"]
[solver]
algorithm = "coupled"
tolerance = 1e-6
max_iterations = 600
[adjoint]
objectives = ["flow"]
parameters = [
  "boundary.xmin.total_pressure", "immersed.permeability", "flow.body_force[0]",
  "fluid.viscosity",
]
tolerance = 1e-10
"#;

#[test]
fn penalised_body_and_total_pressure() {
    let r = check(BODY, 1e-8);
    // more pressure, more flow; more viscosity, less
    let d = |p: &str| {
        r.comparisons
            .iter()
            .find(|c| c.parameter == p)
            .unwrap()
            .adjoint
    };
    assert!(d("boundary.xmin.total_pressure") > 0.0);
    assert!(d("immersed.permeability") > 0.0);
    assert!(d("fluid.viscosity") < 0.0);
}

/// Two runs of the SIMPLEC solver itself, converged to round-off, give the
/// derivative of the adjoint: the equations of the adjoint are those of the
/// solver.
#[test]
fn runs_of_the_solver_agree() {
    let text = BODY
        .replace("algorithm = \"coupled\"\n", "")
        .replace("tolerance = 1e-6", "tolerance = 1e-12")
        .replace("max_iterations = 600", "max_iterations = 4000")
        .replace(
            "quantity = \"mass_flow\"\nboundaries = [\"xmax\"]",
            "quantity = \"volume_integral\"\nzone = \"fluid\"\nfield = \"velocity_x\"",
        );
    let (report, _, fields) = with(&text, run::solve).unwrap();
    let integral = |p: f64| -> f64 {
        let case = read(&text, &[format!("boundary.xmin.total_pressure={p}")]).unwrap();
        let mut s = Session::open(&case, &mut |_| {}).unwrap();
        for _ in 0..200 {
            let rows = s.advance(20, None).unwrap();
            let r = rows.last().unwrap();
            if r.momentum.iter().fold(r.continuity, |a, b| a.max(*b)) < 1e-12 {
                break;
            }
        }
        let f = s.get(&["velocity_x".into(), "volume".into()]).unwrap();
        f["velocity_x"]
            .iter()
            .zip(&f["volume"])
            .map(|(u, v)| u * v)
            .sum()
    };
    let own = &report.objectives[0];
    assert!((integral(0.4) / own.value - 1.0).abs() < 1e-10);
    let h = 4e-3;
    let difference = |h: f64| (integral(0.4 + h) - integral(0.4 - h)) / (2.0 * h);
    let (a, b) = (difference(h), difference(0.5 * h));
    let fd = b + (b - a) / 3.0;
    let d = own.gradient[0].derivative;
    assert!((d / fd - 1.0).abs() < 1e-7, "{d} against {fd}");
    // a resistance anywhere in the duct cannot be neutral on the whole
    let f = &fields[0];
    assert!(f.resistance.iter().sum::<f64>() < 0.0);
}

#[test]
fn what_it_does_not_cover_is_refused() {
    let code = |text: &str| -> String {
        let e = with(text, run::solve).err().expect("refused");
        format!("{e:?}")
    };
    let turbulent = DUCT.replace("[fluid]", "[turbulence]\nmodel = \"k-omega-sst\"\n[fluid]");
    assert!(code(&turbulent).contains("a turbulence model"));
    let extreme = DUCT.replace(
        "quantity = \"mass_average\"\nboundaries = [\"xmax\"]\nfield = \"speed\"",
        "quantity = \"max\"\nboundaries = [\"xmax\"]\nfield = \"speed\"",
    );
    assert!(code(&extreme).contains("no smooth derivative"));
    let unknown = DUCT.replace("\"power\", \"drag.viscous_x\"", "\"loss\"");
    assert!(code(&unknown).contains("known: p_in"));
    let missing = DUCT.replace("\"fluid.density\",", "\"fluid.thermal\",");
    assert!(code(&missing).contains("is not in the case file"));
    let shape = DUCT.replace("\"fluid.density\",", "\"mesh.generate.upper\",");
    assert!(code(&shape).contains("changes the mesh"));
}
