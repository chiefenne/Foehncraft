//! A mass-flow inlet with the variable density of the low-Mach form
//! (BFB-2c): the inlet velocity follows the density of the inlet's own
//! temperature, so the mass flow through it is the given one. Before, the
//! velocity came from the density of the start state: cold gas entering a
//! hot domain took ρ_inlet/ρ_start times its mass flow (air at 300 K into a
//! channel started at 1000 K: 3.3 times).

use foehncraft_flow::case::{FlowCase, run};
use std::path::Path;

const CASE: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 0.2, 0.1]
cells = [20, 4, 1]

[materials.gas]
kind = "gas"
description = "an ideal gas with the molar mass of air and constant properties"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas, rho = p M / (R T)" }
specific_heat = 1005.0
conductivity = 0.03
viscosity = 2e-5

[fluid]
material = "gas"
temperature = 1000.0
operating_pressure = 101325.0
pressure_values = "gauge"

[energy]
initial = "1000 - 100*x"
density = "variable"

[initial]
velocity = [0.05, 0.0, 0.0]

[boundary.xmin]
type = "mass-flow-inlet"
mass_flow = 0.005
[boundary.xmin.energy]
temperature = 300.0

[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0

[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
heat_flux = 0.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
heat_flux = 0.0

[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
max_iterations = 60
log_every = 60

[verification]
require_convergence = false
"#;

#[test]
fn a_mass_flow_inlet_holds_its_mass_flow_with_variable_density() {
    let base = Path::new(env!("CARGO_MANIFEST_DIR"));
    let case = FlowCase::from_toml(CASE, base).unwrap();
    let dir =
        std::env::temp_dir().join(format!("foehncraft_mass_flow_inlet_{}", std::process::id()));
    let rep = run(&case, "mass_flow_inlet", &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let s = &rep.solves[0];
    let m = |n: &str| {
        s.boundaries
            .iter()
            .find(|b| b.name == n)
            .unwrap_or_else(|| panic!("no boundary {n}"))
            .mass_flow
    };
    let (m_in, m_out) = (m("xmin"), m("xmax"));
    // the given mass flow, to round-off (it was 3.3 times that)
    assert!(
        (m_in + 0.005).abs() < 1e-12,
        "inlet {m_in} kg/s, given 0.005"
    );
    // what enters leaves, to the convergence of the steady run
    assert!((m_out / 0.005 - 1.0).abs() < 1e-2, "outlet {m_out} kg/s");
}
