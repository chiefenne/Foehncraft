//! User monitors (D425 part 3): `[[monitor]]` tables give `monitors.csv`,
//! the `monitor.<name>` log columns and the last values in the report.
//! Checked against exact solutions (the torque of Taylor-Couette flow, the
//! wall shear of plane Poiseuille flow, the heat flow through a plane wall),
//! against the other tables of the run (`boundaries.csv`, `forces.csv`), on
//! one and four threads, over a restart, and the MON diagnostics.
#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::csvhead::split;
use foehncraft_flow::diag;
use foehncraft_flow::monitors::MonitorSection;
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_monitors_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn example(file: &str, sets: &[&str]) -> FlowCase {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow")
        .join(file);
    let sets: Vec<String> = sets.iter().map(|s| (*s).to_string()).collect();
    FlowCase::from_file_with(&p, &sets).unwrap()
}

fn case(text: &str) -> FlowCase {
    FlowCase::from_toml(text, Path::new(".")).unwrap()
}

/// The columns and rows of a table after its comment lines.
fn table(path: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<String> = lines
        .next()
        .unwrap()
        .split(',')
        .map(str::to_string)
        .collect();
    let rows = lines
        .map(|l| l.split(',').map(|v| v.parse::<f64>().unwrap()).collect())
        .collect();
    (head, rows)
}

/// The last value of column `name`.
fn last(t: &(Vec<String>, Vec<Vec<f64>>), name: &str) -> f64 {
    let i =
        t.0.iter()
            .position(|c| c == name)
            .unwrap_or_else(|| panic!("no column {name} in {:?}", t.0));
    t.1.last().unwrap()[i]
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn the_taylor_couette_torque_is_the_exact_one() {
    let d = out("couette");
    let c = example("monitors_taylor_couette.toml", &[]);
    let rep = run(&c, "couette", &d, |_| {}).unwrap();
    let t = table(&d.join("monitors.csv"));
    // T = 4 π μ ω R1² R2² / (R2² − R1²) per depth
    let (mu, w, r1, r2, depth) = (5e-4, 10.0, 0.05, 0.10, 0.01);
    let exact = 4.0 * PI * mu * w * r1 * r1 * r2 * r2 / (r2 * r2 - r1 * r1) * depth;
    let inner = last(&t, "torque_inner");
    let outer = last(&t, "torque_outer");
    assert!(rel(-inner, exact) < 0.02, "inner {inner} exact {exact}");
    assert!(rel(outer, exact) < 0.02, "outer {outer} exact {exact}");
    // power = torque × ω, in every row
    for r in &t.1 {
        let i = |n: &str| t.0.iter().position(|c| c == n).unwrap();
        assert!(rel(r[i("shaft_power")], r[i("torque_inner")] * w) < 1e-14);
    }
    // a force is the sum of its parts; on a whole cylinder next to nothing
    let f = last(&t, "force_inner.x");
    let parts = last(&t, "force_inner.pressure_x") + last(&t, "force_inner.viscous_x");
    assert!((f - parts).abs() <= 1e-12 * exact);
    assert!(f.abs() < 1e-6 * exact / r1);
    // the expression: the moment coefficient of the torque
    let cm = last(&t, "moment_coefficient");
    let q = 0.5 * (w * r1) * (w * r1) * (2.0 * r1 * depth) * r1;
    assert!(rel(cm, inner / q) < 1e-14, "{cm}");
    // one row per outer iteration
    assert_eq!(t.1.len(), rep.solves[0].iterations);
    // the log columns and the report
    let log = std::fs::read_to_string(d.join("flow.log")).unwrap();
    assert!(log.contains("torque_inner shaft_power"), "log columns");
    assert!(log.contains("monitor torque_inner = "));
    let m = &rep.solves[0].monitors;
    assert_eq!(m.len(), t.0.len() - 1);
    assert_eq!(m[0].name, "torque_inner");
    assert_eq!(m[0].unit, "N m");
    assert_eq!(m[0].value, inner);
    // the header: version 2, units of every monitor column
    let text = std::fs::read_to_string(d.join("monitors.csv")).unwrap();
    let (toml, _) = split(&text);
    let h: toml::Table = toml::from_str(&toml).unwrap();
    assert_eq!(h["format"].as_str(), Some("foehncraft-monitors"));
    assert_eq!(h["version"].as_integer(), Some(2));
    assert_eq!(h["columns"]["shaft_power"]["unit"].as_str(), Some("W"));
    assert_eq!(h["columns"]["force_inner.x"]["unit"].as_str(), Some("N"));
    let _ = std::fs::remove_dir_all(&d);
}

const POISEUILLE: &str = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.4, 0.1, 0.01]
cells = [40, 32, 1]
[fluid]
density = 1.0
viscosity = 0.01
[boundary.xmin]
type = "velocity-inlet"
profile = "analytic"
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-10
max_iterations = 3000
[solver.momentum]
relaxation = 0.9
[analytic]
type = "poiseuille"
upper = 0.1
mean_velocity = 0.05
x_outlet = 0.4
[[monitor]]
name = "drag"
quantity = "force"
boundaries = ["ymin"]
[[monitor]]
name = "out"
quantity = "mass_flow"
boundaries = ["xmax"]
[[monitor]]
name = "inflow"
quantity = "mass_flow"
boundaries = ["xmin"]
[[monitor]]
name = "volume_out"
quantity = "volume_flow"
boundaries = ["xmax"]
[[monitor]]
name = "p_in"
quantity = "area_average"
field = "pressure"
boundaries = ["xmin"]
[[monitor]]
name = "u_max"
quantity = "max"
field = "velocity_x"
boundaries = ["xmax"]
[output]
vtkhdf = false
wall_csv = false
"#;

#[test]
fn the_poiseuille_wall_force_and_flows_agree_with_the_exact_ones_and_the_tables() {
    let d = out("poiseuille");
    let c = case(POISEUILLE);
    run(&c, "poiseuille", &d, |_| {}).unwrap();
    let t = table(&d.join("monitors.csv"));
    // τ_w = 6 μ U / H over the wall area L × depth, in +x on the wall
    let (mu, u, h, l, depth) = (0.01, 0.05, 0.1, 0.4, 0.01);
    let exact = 6.0 * mu * u / h * l * depth;
    let fx = last(&t, "drag.x");
    assert!(rel(fx, exact) < 0.03, "wall force {fx} exact {exact}");
    // the mass flows: in = −out, ρ U H depth (the inlet profile taken at
    // the face centres: the midpoint rule over 32 faces), and the volume flow
    let m_out = last(&t, "out");
    assert!(rel(m_out, u * h * depth) < 2e-3, "{m_out}");
    assert!(rel(-last(&t, "inflow"), m_out) < 1e-8);
    // (the volume flow from the boundary velocities, the mass flow from the
    // face fluxes: equal to the convergence)
    let v_out = last(&t, "volume_out");
    assert!(rel(v_out, m_out) < 1e-6, "{v_out} {m_out}");
    // the centre-line speed 1.5 U at the outlet (the cell next to it)
    assert!(rel(last(&t, "u_max"), 1.5 * u) < 0.01);
    // the inlet pressure: dp/dx = 12 μ U / H² over the length
    assert!(rel(last(&t, "p_in"), 12.0 * mu * u / (h * h) * l) < 0.03);
    // the same numbers as boundaries.csv
    let b = std::fs::read_to_string(d.join("boundaries.csv")).unwrap();
    let mut lines = b.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |n: &str| head.iter().position(|c| *c == n).unwrap();
    for r in lines {
        let v: Vec<&str> = r.split(',').collect();
        let f = |n: &str| v[col(n)].parse::<f64>().unwrap();
        match v[0] {
            "xmax" => assert!(rel(f("mass_flow"), m_out) < 1e-12, "mass flow"),
            "ymin" => assert!(rel(f("force_x"), fx) < 1e-12, "wall force"),
            _ => {}
        }
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn the_heat_flow_through_a_plane_wall_is_k_dt_over_l() {
    let d = out("plane_wall");
    let c = case(
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.1]
cells = [8, 16, 1]
[fluid]
density = 1.0
viscosity = 1e-3
specific_heat = 1000.0
conductivity = 2.0
temperature = 300.0
[energy]
initial = 305.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
temperature = 310.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
temperature = 300.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-30
max_iterations = 60
[solver.energy]
tolerance = 1e-14
max_iter = 500
[verification]
require_convergence = false
[[monitor]]
name = "q_hot"
quantity = "heat_flow"
boundaries = ["ymin"]
[[monitor]]
name = "q_cold"
quantity = "heat_flow"
boundaries = ["ymax"]
[[monitor]]
name = "flux_hot"
quantity = "heat_flux"
boundaries = ["ymin"]
[[monitor]]
name = "t_mean"
quantity = "volume_average"
field = "temperature"
zone = "fluid"
[[monitor]]
name = "net"
expression = "q_hot + q_cold"
unit = "W"
[output]
vtkhdf = false
wall_csv = false
"#,
    );
    run(&c, "plane_wall", &d, |_| {}).unwrap();
    let t = table(&d.join("monitors.csv"));
    // k ΔT / L over the area 1 m × 0.1 m: 2 W, into the fluid at the hot wall
    let exact = 2.0 * 10.0 / 1.0 * 0.1;
    assert!(
        rel(last(&t, "q_hot"), exact) < 1e-6,
        "{}",
        last(&t, "q_hot")
    );
    assert!(rel(-last(&t, "q_cold"), exact) < 1e-6);
    assert!(rel(last(&t, "flux_hot"), exact / 0.1) < 1e-6);
    assert!(rel(last(&t, "t_mean"), 305.0) < 1e-9);
    assert!(last(&t, "net").abs() < 1e-6 * exact);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn transient_forces_match_forces_csv() {
    let d = out("cylinder");
    let mut c = example(
        "cylinder_re100_short.toml",
        &["time.steps=4", "time.end_time=1e9"],
    );
    c.monitors = vec![MonitorSection {
        name: "cyl".into(),
        quantity: Some("force".into()),
        boundaries: vec!["cylinder".into()],
        ..Default::default()
    }];
    run(&c, "cylinder", &d, |_| {}).unwrap();
    let m = table(&d.join("monitors.csv"));
    let f = table(&d.join("forces.csv"));
    assert_eq!(m.0[..2], ["step".to_string(), "time".to_string()]);
    assert_eq!(m.1.len(), f.1.len(), "one row per row of forces.csv");
    for (a, b) in m.1.iter().zip(&f.1) {
        assert_eq!(a[0], b[0]);
        for (k, n) in ["cylinder_fx", "cylinder_fy"].iter().enumerate() {
            let j = f.0.iter().position(|c| c == n).unwrap();
            assert!(
                (a[2 + k] - b[j]).abs() <= 1e-12 * b[j].abs().max(1e-30),
                "{n}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&d);
}

fn cavity(iterations: usize) -> FlowCase {
    let mut c = case(
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [24, 24, 1]
[fluid]
viscosity = 0.01
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-14
log_every = 5
[[monitor]]
name = "lid"
quantity = "force"
boundaries = ["ymax"]
[[monitor]]
name = "speed"
quantity = "volume_average"
field = "speed"
zone = "fluid"
[[monitor]]
name = "lid_cf"
expression = "lid_x / 0.025"
[output]
vtkhdf = false
wall_csv = false
"#,
    );
    c.solver.max_iterations = iterations;
    c
}

#[test]
fn monitors_have_the_same_bits_on_any_thread_count_and_over_a_restart() {
    let runs: Vec<String> = [1, 4]
        .iter()
        .map(|&n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
                .install(|| {
                    let d = out(&format!("threads{n}"));
                    run(&cavity(40), "cavity", &d, |_| {}).unwrap();
                    let t = std::fs::read_to_string(d.join("monitors.csv")).unwrap();
                    let _ = std::fs::remove_dir_all(&d);
                    t
                })
        })
        .collect();
    assert_eq!(runs[0], runs[1]);
    // 20 iterations, a restart, 20 more: the same file as 40 at once
    let parts = out("parts");
    let mut a = cavity(20);
    a.run.restart_final = true;
    run(&a, "cavity", &parts, |_| {}).unwrap();
    let mut b = cavity(40);
    b.run.restart = Some(parts.join("restart.h5"));
    run(&b, "cavity", &parts, |_| {}).unwrap();
    let p = std::fs::read_to_string(parts.join("monitors.csv")).unwrap();
    let r = std::fs::read_to_string(parts.join("residuals.csv")).unwrap();
    assert_eq!(p.matches("# format = ").count(), 1);
    assert_eq!(p, runs[0]);
    assert_eq!(r.matches("# format = ").count(), 1);
    let _ = std::fs::remove_dir_all(&parts);
}

#[test]
fn monitors_grow_during_the_run() {
    let d = out("grow");
    let file = d.join("monitors.csv");
    let mut seen = std::collections::BTreeSet::new();
    run(&cavity(40), "cavity", &d, |_| {
        if let Ok(t) = std::fs::read_to_string(&file) {
            seen.insert(t.lines().filter(|l| !l.starts_with('#')).count());
        }
    })
    .unwrap();
    assert!(seen.iter().any(|&n| n > 1 && n < 41), "{seen:?}");
    let _ = std::fs::remove_dir_all(&d);
}

/// The code of the error of reading `extra` into the cavity case.
fn code(extra: &str) -> String {
    let text = format!(
        "{}\n{extra}",
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [4, 4, 1]
[fluid]
viscosity = 0.01
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
"#
    );
    let Err(e) = FlowCase::from_toml(&text, Path::new(".")).and_then(|c| c.validate()) else {
        panic!("no error for {extra}");
    };
    diag::of_error(&e).code.to_string()
}

#[test]
fn wrong_monitors_name_their_code() {
    let force = "[[monitor]]\nname = \"a\"\nquantity = \"force\"\nboundaries = [\"ymax\"]\n";
    assert_eq!(code(&format!("{force}{force}")), "MON001");
    assert_eq!(
        code("[[monitor]]\nname = \"Bad name\"\nquantity = \"force\"\nboundaries = [\"ymax\"]"),
        "MON001"
    );
    assert_eq!(
        code("[[monitor]]\nname = \"a\"\nquantity = \"lift\"\nboundaries = [\"ymax\"]"),
        "MON002"
    );
    assert_eq!(
        code("[[monitor]]\nname = \"a\"\nquantity = \"force\"\nboundaries = [\"lid\"]"),
        "MON003"
    );
    assert_eq!(
        code("[[monitor]]\nname = \"a\"\nquantity = \"torque\""),
        "MON004"
    );
    assert_eq!(
        code(
            "[[monitor]]\nname = \"a\"\nquantity = \"area_average\"\nfield = \"temperature\"\nboundaries = [\"ymax\"]"
        ),
        "MON005"
    );
    assert_eq!(
        code(
            "[[monitor]]\nname = \"a\"\nexpression = \"b + 1\"\n[[monitor]]\nname = \"b\"\nexpression = \"a * 2\""
        ),
        "MON006"
    );
    assert_eq!(
        code("[[monitor]]\nname = \"a\"\nquantity = \"heat_flow\"\nboundaries = [\"ymax\"]"),
        "MON007"
    );
    let average = "[[monitor]]\nname = \"a\"\nquantity = \"volume_average\"\nfield = \"speed\"\n";
    assert_eq!(code(&format!("{average}phase = \"water\"")), "MON003");
    assert_eq!(
        code(&format!("{average}zone = \"a\"\nregion = \"b\"")),
        "MON004"
    );
    assert_eq!(code(&format!("{force}phase = \"water\"")), "MON004");
    // a log column of a monitor that is not there
    assert_eq!(
        code(&format!("{force}[log]\ncolumns = [\"monitor.b\"]")),
        diag::CASE_BAD_VALUE
    );
}

/// Water at rest below air, the left half of the box dyed: the volume of
/// the water, and mean, standard deviation and extremes of the dye over the
/// water alone have exact values; over the whole box the standard deviation
/// is another one.
#[test]
fn a_dye_in_one_phase_has_its_exact_mean_and_standard_deviation() {
    let d = out("deviation");
    let c = case(
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.1]
cells = [8, 10, 1]
[fluid]
density = 1.0
viscosity = 1.0e-5
[gravity]
vector = [0.0, -9.81, 0.0]
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1.0e-3
[[vof.phase]]
name = "air"
density = 1.0
viscosity = 1.0e-5
[[vof.region]]
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [2.0, 0.4, 1.0]
[vof.scalar_diffusivity]
dye = [0.0, 0.0]
[scalars.dye]
diffusivity = 1.0e-12
initial = "if(y < 0.4, if(x < 0.25, 1, 0), 3)"
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
algorithm = "piso"
[time]
scheme = "bdf1"
time_step = 1.0e-4
steps = 2
[verification]
require_convergence = false
[[monitor]]
name = "water_volume"
quantity = "volume_integral"
phase = "water"
[[monitor]]
name = "mean"
quantity = "volume_average"
field = "dye"
phase = "water"
[[monitor]]
name = "deviation"
quantity = "volume_deviation"
field = "dye"
phase = "water"
[[monitor]]
name = "lowest"
quantity = "volume_min"
field = "dye"
phase = "water"
[[monitor]]
name = "highest"
quantity = "volume_max"
field = "dye"
phase = "water"
[[monitor]]
name = "air_mean"
quantity = "volume_average"
field = "dye"
phase = "air"
[[monitor]]
name = "box_deviation"
quantity = "volume_deviation"
field = "dye"
[[monitor]]
name = "unmixed_percent"
expression = "100 * deviation / mean"
"#,
    );
    run(&c, "deviation", &d, |_| {}).unwrap();
    let t = table(&d.join("monitors.csv"));
    let near = |name: &str, exact: f64| {
        let v = last(&t, name);
        assert!(
            (v - exact).abs() < 1e-6 * exact.abs().max(1.0),
            "{name} {v}, exact {exact}"
        );
    };
    near("water_volume", 0.04);
    near("mean", 0.25);
    // a share s of ones: sqrt(s (1 - s))
    near("deviation", (0.25_f64 * 0.75).sqrt());
    near("lowest", 0.0);
    near("highest", 1.0);
    near("air_mean", 3.0);
    // 60 % threes, 10 % ones, 30 % zeros
    let (m, m2) = (1.9_f64, 0.6 * 9.0 + 0.1);
    near("box_deviation", (m2 - m * m).sqrt());
    near("unmixed_percent", 100.0 * 3.0_f64.sqrt());
    let _ = std::fs::remove_dir_all(&d);
}
