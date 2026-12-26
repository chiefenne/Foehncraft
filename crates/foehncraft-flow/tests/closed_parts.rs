//! Closed fluid parts of a case of several fluids (D194, stage MF-B): each
//! closed part has its own pressure level, its own buoyancy and, with a
//! variable density, its own thermodynamic pressure (check V7.34).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_closed_parts_{name}_{}",
        std::process::id()
    ))
}

const MATERIALS: &str = r#"
[materials.gas-a]
kind = "gas"
molar_mass = 0.029
density = { form = "ideal-gas" }
viscosity = 1.8e-5
specific_heat = 1005.0
conductivity = 0.026

[materials.gas-b]
kind = "gas"
molar_mass = 0.040
density = { form = "ideal-gas" }
viscosity = 2.2e-5
specific_heat = 520.0
conductivity = 0.0175

[materials.oil]
kind = "liquid"
density = 850.0
viscosity = 0.005
specific_heat = 2000.0
conductivity = 0.13

[materials.conductor]
kind = "solid"
density = 1000.0
specific_heat = 100.0
conductivity = 1e9

[gravity]
vector = [0.0, -9.81, 0.0]

[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
tolerance = 1e-9
max_iterations = 4000

[solver.energy]
tolerance = 1e-11
"#;

fn wall(name: &str, t: f64) -> String {
    format!("[boundary.{name}]\ntype = \"wall\"\n[boundary.{name}.energy]\ntemperature = {t}\n")
}

fn plain(name: &str) -> String {
    format!("[boundary.{name}]\ntype = \"wall\"\n")
}

/// Three fluid parts and four materials between plates that conduct so well
/// that each has the temperature of its ends: a closed cell of `gas-a`
/// between 310 K and 290 K, a closed cell of `gas-b` between 290 K and
/// 305 K, and an open channel of oil.
fn three(energy: &str, buoyancy: &str) -> String {
    let mut t = format!(
        r#"case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.06, 0.02, 0.001]
cells = [48, 20, 1]
split = [
  {{ boundary = "ymin", axis = "x", at = 0.05, name = "oil_in" }},
  {{ boundary = "ymin", axis = "x", at = 0.045, name = "right_low" }},
  {{ boundary = "ymin", axis = "x", at = 0.025, name = "b_low" }},
  {{ boundary = "ymin", axis = "x", at = 0.02, name = "left_low" }},
  {{ boundary = "ymax", axis = "x", at = 0.05, name = "oil_out" }},
  {{ boundary = "ymax", axis = "x", at = 0.045, name = "right_top" }},
  {{ boundary = "ymax", axis = "x", at = 0.025, name = "b_top" }},
  {{ boundary = "ymax", axis = "x", at = 0.02, name = "left_top" }},
]
zones = [
  {{ name = "a", lower = [0.0, 0.0, 0.0], upper = [0.02, 0.02, 0.001] }},
  {{ name = "left", lower = [0.02, 0.0, 0.0], upper = [0.025, 0.02, 0.001] }},
  {{ name = "b", lower = [0.025, 0.0, 0.0], upper = [0.045, 0.02, 0.001] }},
  {{ name = "right", lower = [0.045, 0.0, 0.0], upper = [0.05, 0.02, 0.001] }},
  {{ name = "c", lower = [0.05, 0.0, 0.0], upper = [0.06, 0.02, 0.001] }},
]

[fluid]
material = "gas-a"
temperature = 295.0
operating_pressure = 101325.0
pressure_values = "gauge"

[regions.a]
kind = "fluid"
zones = ["a"]
[regions.b]
kind = "fluid"
zones = ["b"]
material = "gas-b"
operating_pressure = 90000.0
[regions.c]
kind = "fluid"
zones = ["c"]
material = "oil"
{buoyancy}
[regions.left]
kind = "solid"
zones = ["left"]
material = "conductor"
[regions.right]
kind = "solid"
zones = ["right"]
material = "conductor"

[energy]
initial = 295.0
{energy}
"#
    );
    t += MATERIALS;
    t += &wall("xmin", 310.0);
    for n in ["left_low", "left_top"] {
        t += &wall(n, 290.0);
    }
    for n in ["right_low", "right_top"] {
        t += &wall(n, 305.0);
    }
    for n in ["ymin", "ymax", "b_low", "b_top", "xmax"] {
        t += &plain(n);
    }
    t += "[boundary.oil_in]\ntype = \"velocity-inlet\"\nvelocity = [0.0, 0.01, 0.0]\n\
          [boundary.oil_in.energy]\ntemperature = 295.0\n\
          [boundary.oil_out]\ntype = \"static-pressure-outlet\"\npressure = 0.0\n";
    t
}

/// One closed cell alone, a case of one fluid without solids.
fn alone(gas: &str, p_op: f64, left: f64, right: f64, energy: &str) -> String {
    let mut t = format!(
        r#"case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.02, 0.02, 0.001]
cells = [16, 20, 1]

[fluid]
material = "{gas}"
temperature = 295.0
operating_pressure = {p_op:.1}
pressure_values = "gauge"

[energy]
initial = 295.0
{energy}
"#
    );
    t += MATERIALS;
    t += &wall("xmin", left);
    t += &wall("xmax", right);
    t += &plain("ymin");
    t += &plain("ymax");
    t
}

fn solved(text: &str, name: &str) -> FlowReport {
    let dir = out(name);
    let case = FlowCase::from_toml(text, Path::new(".")).unwrap();
    let r = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(r.solves[0].converged, "{name} did not converge");
    r
}

fn heat(r: &FlowReport, boundary: &str) -> f64 {
    let t = r.solves[0]
        .scalars
        .iter()
        .find(|x| x.name == "temperature")
        .unwrap();
    let b = t.boundaries.iter().find(|b| b.boundary == boundary);
    b.unwrap_or_else(|| panic!("no boundary {boundary}"))
        .heat_flow
        .unwrap()
}

fn near(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a / b - 1.0).abs() < tol, "{what}: {a} against {b}");
}

/// V7.34 with the variable density: each closed gas has its own p₀ and
/// convects as in the run where it is the only fluid.
#[test]
fn closed_gases_of_their_own_pressure_equal_the_runs_alone() {
    let keys = VARIABLE;
    let all = solved(&three(keys, ""), "variable");
    let a = solved(&alone("gas-a", 101325.0, 310.0, 290.0, keys), "variable_a");
    let b = solved(&alone("gas-b", 90000.0, 290.0, 305.0, keys), "variable_b");
    // conduction alone would carry k ΔT H/L t: the cells convect
    assert!(heat(&a, "xmin") > 1.5 * 0.026 * 20.0 * 0.001);
    near(heat(&all, "xmin"), heat(&a, "xmin"), 1e-5, "heat of gas a");
    // the plate at 290 K gives gas b nothing: take the hot side
    let hot = heat(&b, "xmax");
    let row = all.solves[0].density.as_ref().unwrap();
    assert_eq!(row.closed_parts.len(), 2, "{:?}", row.closed_parts);
    let p = |r: &FlowReport| r.solves[0].density.as_ref().unwrap().p0;
    for (name, one, fill) in [("a", p(&a), 101325.0), ("b", p(&b), 90000.0)] {
        let part = row.closed_parts.iter().find(|x| x.regions == name).unwrap();
        assert_eq!(part.p0_fill, fill);
        near(part.p0, one, 1e-6, "p0");
        // both cells are warmer than the fill at 295 K
        assert!(part.p0 > 1.001 * fill, "{part:?}");
    }
    let name = "interface-b-right";
    near(heat(&all, name).abs(), hot.abs(), 1e-5, "heat of gas b");
}

/// V7.34 with the Boussinesq model: ρ₀, β and T_ref of every fluid from its
/// own material, the oil without buoyancy.
#[test]
fn boussinesq_of_every_fluid_equals_the_runs_alone() {
    let keys = "[buoyancy]\nmodel = \"boussinesq\"";
    let all = solved(
        &three(
            keys,
            "[regions.c.buoyancy]\nmodel = \"none\"\n[regions.b.buoyancy]\nreference_temperature = 297.0\n",
        ),
        "boussinesq",
    );
    let a = solved(
        &alone("gas-a", 101325.0, 310.0, 290.0, keys),
        "boussinesq_a",
    );
    let own = format!("{keys}\nreference_temperature = 297.0");
    let b = solved(&alone("gas-b", 90000.0, 290.0, 305.0, &own), "boussinesq_b");
    near(heat(&all, "xmin"), heat(&a, "xmin"), 1e-5, "heat of gas a");
    near(
        heat(&all, "interface-b-right").abs(),
        heat(&b, "xmax").abs(),
        1e-5,
        "heat of gas b",
    );
}

const VARIABLE: &str = "density = \"variable\"\nthermodynamic_pressure = \"closed-volume\"\n\
                        [buoyancy]\nmodel = \"variable-density\"";

/// The case of `text` in time up to `end` (s), in steps of 0.05 s.
fn until(text: &str, end: f64) -> FlowCase {
    let t = text.replace("max_iterations = 4000", "outer_iterations = 200")
        + &format!("\n[time]\nscheme = \"bdf2\"\ntime_step = 0.05\nend_time = {end}\n");
    FlowCase::from_toml(&t, Path::new(".")).unwrap()
}

fn go(case: &FlowCase, name: &str) -> FlowReport {
    run(case, name, &out(name), |_| {}).unwrap()
}

/// p₀ of the closed part of region `name`.
fn part(r: &FlowReport, name: &str) -> f64 {
    let d = r.solves[0].density.as_ref().unwrap();
    let part = d.closed_parts.iter().find(|x| x.regions == name);
    part.unwrap().p0
}

/// In time the pressure of every closed gas follows its own heat, as in the
/// runs alone.
#[test]
fn transient_closed_gases_equal_the_runs_alone() {
    let all = go(&until(&three(VARIABLE, ""), 0.6), "transient");
    let a = go(
        &until(&alone("gas-a", 101325.0, 310.0, 290.0, VARIABLE), 0.6),
        "transient_a",
    );
    let b = go(
        &until(&alone("gas-b", 90000.0, 290.0, 305.0, VARIABLE), 0.6),
        "transient_b",
    );
    for (name, one, fill) in [("a", &a, 101325.0), ("b", &b, 90000.0)] {
        let alone = one.solves[0].density.as_ref().unwrap().p0;
        // relative to the rise of the pressure
        near(part(&all, name) - fill, alone - fill, 1e-3, name);
        assert!((alone - fill).abs() > 1e-4 * fill, "{name}: {alone}");
    }
    for name in ["", "_a", "_b"] {
        let _ = std::fs::remove_dir_all(out(&format!("transient{name}")));
    }
}

/// A restart in the middle continues to the same pressures.
#[cfg(feature = "hdf5")] // restart files are HDF5
#[test]
fn closed_parts_continue_from_a_restart() {
    let all = go(&until(&three(VARIABLE, ""), 0.6), "restart");
    let mut first = until(&three(VARIABLE, ""), 0.25);
    first.run.restart_final = true;
    go(&first, "restart_first");
    let mut second = until(&three(VARIABLE, ""), 0.6);
    second.run.restart = Some(out("restart_first").join("restart.h5"));
    let resumed = go(&second, "restart_second");
    for name in ["a", "b"] {
        near(part(&resumed, name), part(&all, name), 1e-9, "p0 resumed");
    }
    for name in ["", "_first", "_second"] {
        let _ = std::fs::remove_dir_all(out(&format!("restart{name}")));
    }
}

/// The coupled solver pins every closed part as well. The open part starts
/// at the pressure of its outlet, also with gravity.
#[test]
fn coupled_solver_runs_closed_parts() {
    let keys = "[buoyancy]\nmodel = \"boussinesq\"";
    let own = "[regions.c.buoyancy]\nmodel = \"none\"\n";
    let simplec = solved(&three(keys, own), "simplec");
    let text = three(keys, own).replace("[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    let text = text.replace("pressure = 0.0\n", "pressure = 5.0\n");
    let coupled = solved(&text, "coupled");
    let level = coupled
        .start_values
        .iter()
        .find(|v| v.quantity == "pressure");
    assert_eq!(level.map(|v| v.source.as_str()), Some("boundary oil_out"));
    near(heat(&coupled, "xmin"), heat(&simplec, "xmin"), 1e-5, "heat");
}

fn refused(text: &str) -> (String, String) {
    let e = match FlowCase::from_toml(text, Path::new(".")) {
        Err(e) => e,
        Ok(c) => match run(&c, "refused", &out("refused"), |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// What a closed part cannot be: a gas of variable density at a constant
/// p₀ (BUO005), and a region buoyancy without its model (REG011).
#[test]
fn wrong_closed_parts_are_refused() {
    let vary = "density = \"variable\"\n[buoyancy]\nmodel = \"variable-density\"";
    let (code, msg) = refused(&three(vary, ""));
    assert_eq!(code, "BUO005", "{msg}");
    assert!(msg.contains("closed-volume"), "{msg}");
    let (code, msg) = refused(&three(
        "",
        "[regions.b.buoyancy]\nreference_temperature = 297.0\n",
    ));
    assert_eq!(code, "REG011", "{msg}");
    let (code, msg) = refused(&three(
        "[buoyancy]\nmodel = \"boussinesq\"",
        "[regions.c.buoyancy]\nmodel = \"variable-density\"\n",
    ));
    assert_eq!(code, "REG011", "{msg}");
}
