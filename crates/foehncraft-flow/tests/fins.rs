//! Fins (D194, check V7.35): the fin efficiency against the formula of the
//! straight fin.

use foehncraft_flow::case::{FlowCase, run};
use std::path::Path;

/// A straight aluminium fin of 20 mm and a half thickness of 0.1 mm, its
/// base at 330 K, h = 100 W/(m² K) to air at 300 K on its side, the tip
/// adiabatic: Q = h A θ_b tanh(m L)/(m L), m² = h/(k t/2). (A conjugate case
/// has a fluid: the air channel below the middle of the fin is cut off by a
/// contact resistance of 10⁹ m² K/W.)
#[test]
fn a_straight_fin_has_the_efficiency_of_the_formula() {
    let text = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
lower = [0.0, -0.001, 0.0]
upper = [0.02, 0.0001, 0.001]
cells = [80, 6, 1]
segments = { y = [ { to = 0.0, cells = 4, ratio = 1.0 }, { to = 0.0001, cells = 2, ratio = 1.0 } ] }
split = [
  { boundary = "xmin", axis = "y", at = 0.0, name = "base" },
  { boundary = "xmax", axis = "y", at = 0.0, name = "tip" },
]
zones = [
  { name = "air", lower = [0.0, -0.001, 0.0], upper = [0.02, 0.0, 0.001] },
  { name = "fin", lower = [0.0, 0.0, 0.0], upper = [0.02, 0.0001, 0.001] },
]

[fluid]
material = "air"
temperature = 300.0
pressure_values = "gauge"

[materials.aluminium-fin]
kind = "solid"
density = 2700.0
specific_heat = 900.0
conductivity = 220.0

[regions.fin]
kind = "solid"
zones = ["fin"]
material = "aluminium-fin"

[interfaces.middle]
regions = ["fluid", "fin"]
contact_resistance = 1e9

[energy]
initial = 320.0
temperature_dependent = false

[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
[boundary.xmin.energy]
temperature = 300.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "symmetry"
[boundary.base]
type = "wall"
[boundary.base.energy]
temperature = 330.0
[boundary.tip]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
heat_transfer_coefficient = 100.0
ambient_temperature = 300.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
tolerance = 1e-9
max_iterations = 2000
[solver.energy]
relaxation = 1.0
preconditioner = "reduction"
"#;
    let case = FlowCase::from_toml(text, Path::new(".")).unwrap();
    let dir = std::env::temp_dir().join(format!("foehncraft_straight_fin_{}", std::process::id()));
    let rep = run(&case, "straight-fin", &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = &rep.solves[0];
    assert!(s.converged);
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let q = |n: &str| {
        let b = t.boundaries.iter().find(|b| b.boundary == n).unwrap();
        b.heat_flow.unwrap()
    };
    let (h, k, half, l, depth) = (100.0f64, 220.0, 1e-4, 0.02, 0.001);
    let ml = (h / (k * half)).sqrt() * l;
    let efficiency = -q("ymax") / (h * l * depth * 30.0);
    let exact = ml.tanh() / ml;
    assert!((exact - 0.6479).abs() < 1e-4);
    assert!(
        (efficiency / exact - 1.0).abs() < 1e-3,
        "{efficiency} against {exact}"
    );
    assert!((q("base") / -q("ymax") - 1.0).abs() < 1e-6);
}
