//! A thin wall between two fluids and the numbers of a heat exchanger
//! (D194, stage MF-D), docs/requirements/stage7-energy-buoyancy-cht.md §9c,
//! second run of check V7.33.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::exchanger::Exchanger;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_thin_{name}_{}", std::process::id()))
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = out(name);
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    rep
}

const EXCHANGER: &str = "
[[output.exchangers]]
hot = \"water\"
cold = \"oil\"
";

/// V7.33 with the plate meshed (two cells across).
fn meshed() -> String {
    std::fs::read_to_string(cases().join("cht_counterflow_two_fluids.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        + EXCHANGER
}

fn swap(t: &str, a: &str, b: &str) -> String {
    assert!(t.contains(a), "`{a}` is not in the case");
    t.replace(a, b)
}

/// The same exchanger with the plate as a thin wall: the oil channel moves
/// down by the 0.5 mm of the plate, whose cells and region go.
fn thin() -> String {
    let mut t = meshed();
    for (a, b) in [
        (
            "upper = [0.5, 0.0045, 0.001]\ncells = [200, 18, 1]",
            "upper = [0.5, 0.004, 0.001]\ncells = [200, 16, 1]",
        ),
        (
            "  { boundary = \"xmin\", axis = \"y\", at = 0.0025, name = \"oil_out\" },\n  { boundary = \"xmin\", axis = \"y\", at = 0.002, name = \"plate_left\" },\n",
            "  { boundary = \"xmin\", axis = \"y\", at = 0.002, name = \"oil_out\" },\n",
        ),
        (
            "  { boundary = \"xmax\", axis = \"y\", at = 0.0025, name = \"oil_in\" },\n  { boundary = \"xmax\", axis = \"y\", at = 0.002, name = \"plate_right\" },\n",
            "  { boundary = \"xmax\", axis = \"y\", at = 0.002, name = \"oil_in\" },\n",
        ),
        (
            "  { name = \"plate\", lower = [0.0, 0.002, 0.0], upper = [0.5, 0.0025, 0.001] },\n",
            "",
        ),
        (
            "lower = [0.0, 0.0025, 0.0], upper = [0.5, 0.0045, 0.001]",
            "lower = [0.0, 0.002, 0.0], upper = [0.5, 0.004, 0.001]",
        ),
        (
            "[regions.plate]\nkind = \"solid\"\nzones = [\"plate\"]\nmaterial = \"plate-steel\"",
            "[interfaces.plate]\nregions = [\"water\", \"oil\"]\nthin_wall = { thickness = 5e-4, material = \"plate-steel\" }",
        ),
        ("(y - 0.0025)", "(y - 0.002)"),
        (
            "[boundary.plate_left]\ntype = \"wall\"\n[boundary.plate_right]\ntype = \"wall\"\n",
            "",
        ),
    ] {
        t = swap(&t, a, b);
    }
    t
}

fn exchanger(r: &FlowReport) -> &Exchanger {
    let s = &r.solves[0];
    assert!(s.converged);
    &s.exchangers[0]
}

fn near(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a / b - 1.0).abs() < tol, "{what}: {a} against {b}");
}

/// The code and message a case text is refused with.
fn refused(text: &str) -> (String, String) {
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, "refused", &out("refused"), |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// V7.33, second run: the plate as a thin wall against the plate with
/// cells, and both against ε–NTU with the fully developed Nu = 5.385
/// (C_r = 1, NTU = 3.446, UA = 143.56 W/(m² K) × 0.5 m × 1 mm).
#[test]
fn the_thin_plate_gives_the_exchanger_of_the_meshed_plate() {
    let (a, b) = (run_case(&meshed(), "meshed"), run_case(&thin(), "thin"));
    let (m, t) = (exchanger(&a), exchanger(&b));
    println!("meshed {m:?}\nthin {t:?}");
    for x in [m, t] {
        assert_eq!(x.name, "water-oil");
        near(x.effectiveness, 0.7751, 0.02, "ε against ε–NTU");
        near(x.ntu, 3.446, 0.03, "NTU");
        near(x.ua, 143.56 * 0.5 * 0.001, 0.03, "UA");
        near(x.capacity_ratio, 1.0, 2e-3, "C_r");
        near(x.hot.heat, x.cold.heat, 1e-4, "hot against cold");
    }
    near(t.duty, m.duty, 5e-3, "duty, thin against meshed");
    near(
        t.effectiveness,
        m.effectiveness,
        5e-3,
        "ε, thin against meshed",
    );
    near(t.ntu, m.ntu, 5e-3, "NTU, thin against meshed");
    // the two walls of the thin plate: one heat flow, two temperatures
    let s = &b.solves[0];
    let e = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let q = (e.boundaries.iter())
        .find(|x| x.interface.is_some() && x.boundary == "interface-oil-water")
        .and_then(|x| x.heat_flow)
        .unwrap();
    near(q.abs(), t.duty, 1e-4, "heat through the plate");
}

/// The coupled solver with a thin wall gives the exchanger of SIMPLEC.
#[test]
fn the_coupled_solver_takes_a_thin_wall_between_fluids() {
    let t = swap(&thin(), "[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    let (a, b) = (run_case(&thin(), "simplec"), run_case(&t, "coupled"));
    let (a, b) = (exchanger(&a), exchanger(&b));
    near(b.duty, a.duty, 1e-4, "duty");
}

/// Two streams of one fluid, without a material or a temperature of their
/// own: the thin wall alone makes them two fluids.
#[test]
fn a_thin_wall_parts_two_streams_of_one_fluid() {
    let t = swap(
        &thin(),
        "zones = [\"oil\"]\nmaterial = \"light-oil\"",
        "zones = [\"oil\"]",
    );
    let r = run_case(&t, "one_fluid");
    let x = exchanger(&r);
    near(x.hot.heat, x.cold.heat, 1e-4, "hot against cold");
    // C_r = 0.408 (the capacity rates of the two inlets) and NTU = 9.8
    // (Nu = 5.385 on both sides): ε = 0.998; the duty holds 0.2 % that the
    // fixed inlet temperature conducts into the slow stream
    let (cr, ntu) = (x.capacity_ratio, 9.8f64);
    near(cr, 0.408, 2e-3, "C_r");
    let e = (-ntu * (1.0 - cr)).exp();
    near(
        x.effectiveness,
        (1.0 - e) / (1.0 - cr * e),
        3e-3,
        "ε against ε–NTU",
    );
}

/// The exchanger columns of the log and the report do not change the run.
#[test]
fn the_exchanger_values_do_not_change_the_result() {
    let with = run_case(&thin(), "with");
    let without = run_case(&swap(&thin(), EXCHANGER, ""), "without");
    let t = |r: &FlowReport| {
        let s = &r.solves[0];
        let e = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
        let b = e.boundaries.iter().find(|b| b.boundary == "xmax").unwrap();
        (s.iterations, b.mixed_mean.unwrap().to_bits())
    };
    assert_eq!(t(&with), t(&without));
    assert!(without.solves[0].exchangers.is_empty());
}

/// EXC001 and CHT004: exchangers and thin walls that cannot be.
#[test]
fn exchangers_and_thin_walls_that_cannot_be_are_refused() {
    let t = thin();
    let with = |hot: &str, cold: &str| {
        swap(
            &t,
            "hot = \"water\"\ncold = \"oil\"",
            &format!("hot = \"{hot}\"\ncold = \"{cold}\""),
        )
    };
    for (text, code, words) in [
        (with("steam", "oil"), "EXC001", "not a fluid region"),
        (with("oil", "oil"), "EXC001", "same region"),
        (t.clone() + EXCHANGER, "EXC001", "used twice"),
        (
            swap(&meshed(), "cold = \"oil\"", "cold = \"plate\""),
            "EXC001",
            "not a fluid region",
        ),
        // no thin wall in the entry: the fluids touch
        (
            swap(
                &swap(&t, EXCHANGER, ""),
                "thin_wall = { thickness = 5e-4, material = \"plate-steel\" }",
                "contact_resistance = 1e-4",
            ),
            "CHT004",
            "or a thin_wall between two fluid regions",
        ),
        (
            swap(
                &meshed(),
                "[energy]\n",
                "[interfaces.film]\nregions = [\"water\", \"oil\"]\n\
                 contact_resistance = 1e-4\n\n[energy]\n",
            ),
            "CHT004",
            "between two fluids it is a thin_wall",
        ),
    ] {
        let (c, msg) = refused(&text);
        assert_eq!(c, code, "{msg}");
        assert!(msg.contains(words), "{msg}");
    }
}

/// Two turbulent air streams (Re = 3.6·10⁴, wall functions, μ(T) and k(T))
/// in counterflow on the two sides of a plastic plate of 1 mm.
fn air(meshed: bool) -> String {
    let (d, plate) = if meshed { (1e-3, 4) } else { (0.0, 0) };
    let (lo, hi, top) = (0.01, 0.01 + d, 0.02 + d);
    let wall = if meshed {
        r#"
[regions.plate]
kind = "solid"
zones = ["plate"]
material = "plastic"
[boundary.plate_left]
type = "wall"
[boundary.plate_right]
type = "wall"
"#
        .to_string()
    } else {
        r#"
[interfaces.plate]
regions = ["hot", "cold"]
thin_wall = { thickness = 1e-3, conductivity = 0.2 }
"#
        .to_string()
    };
    let (seg, split_l, split_r, zone) = if meshed {
        (
            format!("{{ to = {hi}, cells = {plate}, ratio = 1.0 }},"),
            format!("{{ boundary = \"xmin\", axis = \"y\", at = {lo}, name = \"plate_left\" }},"),
            format!("{{ boundary = \"xmax\", axis = \"y\", at = {lo}, name = \"plate_right\" }},"),
            format!("{{ name = \"plate\", lower = [0.0, {lo}, 0.0], upper = [0.5, {hi}, 0.01] }},"),
        )
    } else {
        Default::default()
    };
    let cells = 24 + plate;
    format!(
        r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.5, {top}, 0.01]
cells = [50, {cells}, 1]
segments = {{ y = [ {{ to = {lo}, cells = 12, ratio = 1.0 }}, {seg} {{ to = {top}, cells = 12, ratio = 1.0 }} ] }}
split = [
  {{ boundary = "xmin", axis = "y", at = {hi}, name = "cold_out" }},
  {split_l}
  {{ boundary = "xmax", axis = "y", at = {hi}, name = "cold_in" }},
  {split_r}
]
zones = [
  {{ name = "hot", lower = [0.0, 0.0, 0.0], upper = [0.5, {lo}, 0.01] }},
  {zone}
  {{ name = "cold", lower = [0.0, {hi}, 0.0], upper = [0.5, {top}, 0.01] }},
]

[fluid]
material = "air"
temperature = 330.0
pressure_values = "gauge"

[materials.plastic]
kind = "solid"
density = 1000.0
specific_heat = 1500.0
conductivity = 0.2

[turbulence]
model = "k-omega-sst"

[regions.hot]
kind = "fluid"
zones = ["hot"]
temperature = 360.0
[regions.hot.initial]
velocity = [30.0, 0.0, 0.0]
temperature = 360.0

[regions.cold]
kind = "fluid"
zones = ["cold"]
temperature = 300.0
[regions.cold.initial]
velocity = [-30.0, 0.0, 0.0]
temperature = 300.0
{wall}
[energy]
initial = 330.0

[boundary.xmin]
type = "velocity-inlet"
velocity = [30.0, 0.0, 0.0]
turbulence_intensity = 0.05
viscosity_ratio = 20.0
[boundary.xmin.energy]
temperature = 360.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.cold_in]
type = "velocity-inlet"
velocity = [-30.0, 0.0, 0.0]
turbulence_intensity = 0.05
viscosity_ratio = 20.0
[boundary.cold_in.energy]
temperature = 300.0
[boundary.cold_out]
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
tolerance = 1e-7
max_iterations = 2000

[[output.exchangers]]
hot = "hot"
cold = "cold"
"#
    )
}

/// The wall functions of both fluids in series with a thin wall: the plate
/// without cells passes the heat of the plate with cells.
#[test]
fn turbulent_streams_on_both_sides_of_a_thin_wall() {
    let (a, b) = (
        run_case(&air(true), "air_meshed"),
        run_case(&air(false), "air_thin"),
    );
    let (m, t) = (exchanger(&a), exchanger(&b));
    println!("meshed {m:?}\nthin {t:?}");
    near(t.duty, m.duty, 5e-3, "duty, thin against meshed");
    near(t.ua, m.ua, 5e-3, "UA, thin against meshed");
    near(t.hot.heat, t.cold.heat, 1e-4, "hot against cold");
}
