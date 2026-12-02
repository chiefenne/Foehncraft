//! Fog in the gas (fog track C2, `[fog]`): a closed box of humid air at
//! 300 K and a saturation ratio of 3 forms fog (nucleation sped up by
//! `factor`) until the gas is near saturation; water and energy are kept to
//! round-off (the latent heat is the row `reaction heat release`), and the
//! checks FOG001 refuse what does not work yet.

use foehncraft_flow::balance::names;
use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::first_law::Group;
use std::path::Path;

const BOX: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.1, 0.1, 0.01]
cells = [4, 4, 1]

[fluid]
density = 1.1
viscosity = 1.8e-5
specific_heat = 1010.0
conductivity = 0.026
operating_pressure = 101325.0
pressure_values = "gauge"

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = 300.0

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = { mass_fractions = { H2O = 0.068, O2 = 0.217, N2 = 0.715 } }
properties = "mixture"

[fog]
factor = 1e12

[boundary.xmin]
type = "wall"
[boundary.xmin.energy]
heat_flux = 0.0
[boundary.xmax]
type = "wall"
[boundary.xmax.energy]
heat_flux = 0.0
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

[time]
scheme = "bdf2"
time_step = 1e-4
end_time = 2e-2

[solver]
tolerance = 1e-8
max_iterations = 100
outer_iterations = 20
outer_tolerance = 1e-10

[verification]
require_convergence = false
"#;

fn dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf()
}

fn out(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("foehncraft_fog_{name}_{}", std::process::id()))
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_supersaturated_box_forms_fog_with_exact_books() {
    let case = FlowCase::from_toml(BOX, &dir()).unwrap();
    let o = out("box");
    let rep = run(&case, "fog_box", &o, |_| {}).unwrap();
    let s = &rep.solves[0];
    let f = &s.balance.as_ref().unwrap().first_law[0];
    // the summary of the report is that of the last step (W): the latent
    // heat in its own row, the books exact
    assert!(
        f.rows
            .iter()
            .any(|r| r.group == Group::Source && r.name == names::REACTION_HEAT),
        "{f:#?}"
    );
    assert!(
        f.relative.abs() < 1e-10,
        "first law of the last step {}",
        f.relative
    );
    // the summary of the whole run (J) in the report: about 2 J of latent
    // heat warm the gas, the books exact
    let md = std::fs::read_to_string(o.join("flow.md")).unwrap();
    let cell = |key: &str| -> f64 {
        let l = md
            .lines()
            .find(|l| l.starts_with(key))
            .unwrap_or_else(|| panic!("{key}"));
        l.split('|')
            .nth(2)
            .unwrap()
            .trim()
            .trim_end_matches(" J")
            .parse()
            .unwrap()
    };
    let q = cell("| reaction heat release |");
    assert!(q > 1.8 && q < 2.5, "latent heat {q} J");
    let rel = cell("| relative (-) |");
    assert!(rel.abs() < 1e-10, "first law of the run {rel}");
    // the fog history: liquid formed, the gas back near saturation
    let csv = std::fs::read_to_string(o.join("fog.csv")).unwrap();
    let last: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|v| v.parse().unwrap())
        .collect();
    let (liquid, number, smax) = (last[4], last[5], last[6]);
    // the box holds 1.1e-4 kg of gas: about 0.8 % of it condenses
    assert!(liquid > 7e-7 && liquid < 1e-6, "liquid {liquid} kg");
    assert!(number > 1e10, "droplets {number}");
    assert!(smax > 1.0 && smax < 1.05, "saturation ratio {smax}");
    // water to round-off: the element accounts of the log (no inflow, the
    // imbalance in kg/s against about 1e-9 kg/s of condensation)
    let log = std::fs::read_to_string(o.join("flow.log")).unwrap();
    let mut n = 0;
    for l in log
        .lines()
        .filter(|l| l.trim_start().starts_with("element "))
    {
        let v: f64 = l
            .split("imbalance")
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(v.abs() < 1e-16, "{l}");
        n += 1;
    }
    assert_eq!(n, 3, "elements H, N, O in the log");
}

#[test]
fn the_reader_refuses_broken_fog_tables() {
    let refused = |text: &str| -> (String, String) {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        (diag::of_error(&e).code.to_string(), format!("{e:#}"))
    };
    // one outer iteration per step
    let (c, m) = refused(&BOX.replace("outer_iterations = 20", "outer_iterations = 1"));
    assert_eq!(c, "FOG001", "{m}");
    assert!(m.contains("outer_iterations"), "{m}");
    // no liquid species
    let (c, m) = refused(&BOX.replace(r#""H2O", "H2O(L)", "O2""#, r#""H2O", "O2""#));
    assert_eq!(c, "FOG001", "{m}");
    // too many nodes
    let (c, _) = refused(&BOX.replace("factor = 1e12", "nodes = 4"));
    assert_eq!(c, "FOG001");
    // a steady case
    let steady = BOX.replace(
        "[time]\nscheme = \"bdf2\"\ntime_step = 1e-4\nend_time = 2e-2\n",
        "",
    );
    let (c, _) = refused(&steady);
    assert_eq!(c, "FOG001");
    assert!(FlowCase::from_toml(BOX, &dir()).is_ok());
}
