//! Fog of other vapours and fog in a reacting gas (fog track C11): closed
//! boxes of n-heptane, of methanol by its own numbers and by the library,
//! and a box whose hot half burns hydrogen while its cold half makes fog;
//! mass and energy are kept to round-off, and FOG001 refuses what cannot
//! work.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::fog::LIBRARY;
use foehncraft_kernels::liquids;
use foehncraft_kernels::nucleation::FogLiquid;
use std::path::Path;

/// Nitrogen at 1 atm and `t` with the vapour `v` at `s` times saturation.
fn vapour_box(v: &str, t: f64, y: f64, fog: &str) -> String {
    format!(
        r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.1, 0.1, 0.01]
cells = [3, 3, 1]

[fluid]
density = 1.3
viscosity = 1.6e-5
specific_heat = 1040.0
conductivity = 0.024
operating_pressure = 101325.0
pressure_values = "gauge"

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = {t}

[species]
names = ["{v}", "{v}(L)", "N2"]
initial = {{ mass_fractions = {{ {v} = {y} }} }}
properties = "mixture"

[fog]
vapour = "{v}"
{fog}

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
scheme = "bdf1"
time_step = 1e-4
end_time = 1e-2

[solver]
tolerance = 1e-8
max_iterations = 100
outer_iterations = 20
outer_tolerance = 1e-10

[output]
derived = ["fog-saturation"]

[verification]
require_convergence = false
"#
    )
}

fn dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf()
}

fn out(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("foehncraft_vapour_{name}_{}", std::process::id()))
}

fn last_row(p: &Path) -> Vec<f64> {
    let csv = std::fs::read_to_string(p).unwrap();
    let l = csv.lines().last().unwrap();
    l.split(',')
        .map(|v| v.parse().unwrap_or(f64::NAN))
        .collect()
}

/// The value (J) of the row `key` of the first law of the run.
fn first_law(o: &Path, key: &str) -> f64 {
    let md = std::fs::read_to_string(o.join("flow.md")).unwrap();
    let l = md
        .lines()
        .find(|l| l.starts_with(&format!("| {key} |")))
        .unwrap_or_else(|| panic!("{key}"));
    let v = l.split('|').nth(2).unwrap().trim();
    v.trim_end_matches(" J").trim().parse().unwrap()
}

/// The largest element imbalance (kg/s) of the log and the elements.
fn elements(o: &Path) -> (f64, usize) {
    let log = std::fs::read_to_string(o.join("flow.log")).unwrap();
    let v: Vec<f64> = log
        .lines()
        .filter(|l| l.trim_start().starts_with("element "))
        .map(|l| {
            let w = l.split("imbalance").nth(1).unwrap();
            w.split_whitespace().next().unwrap().parse().unwrap()
        })
        .collect();
    (v.iter().fold(0.0f64, |a, x| a.max(x.abs())), v.len())
}

/// Runs a box: (liquid kg, droplets, saturation ratio, latent heat J).
fn settle(name: &str, text: &str) -> [f64; 4] {
    let case = FlowCase::from_toml(text, &dir()).unwrap();
    let o = out(name);
    let _ = std::fs::remove_dir_all(&o);
    run(&case, name, &o, |_| {}).unwrap();
    let r = last_row(&o.join("fog.csv"));
    let rel = first_law(&o, "relative (-)");
    assert!(rel.abs() < 1e-9, "{name}: first law {rel}");
    let (worst, n) = elements(&o);
    assert!(n >= 3 && worst < 1e-15, "{name}: {n} elements, {worst:e}");
    [r[4], r[5], r[6], first_law(&o, "reaction heat release")]
}

/// The mass fraction of a vapour at S times saturation in nitrogen.
fn fraction(l: &liquids::LiquidData, t: f64, s: f64) -> f64 {
    let x = s * l.supercooled_pressure(t) / 101_325.0;
    let (a, b) = (x * l.molar_mass, (1.0 - x) * 0.028_013_4);
    a / (a + b)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_heptane_box_condenses_to_saturation_with_exact_books() {
    // S = 20 at 250 K: above the measured critical supersaturation (about
    // 8.4 there), so it nucleates without a factor
    let l = &liquids::N_HEPTANE;
    let y = fraction(l, 250.0, 20.0);
    let [liquid, number, s, heat] = settle(
        "heptane",
        &vapour_box("NC7H16", 250.0, y, "liquid_density = 719.0"),
    );
    assert!((0.98..1.02).contains(&s), "saturation {s}");
    assert!(number > 1e8, "droplets {number}");
    // the latent heat is that of the liquid library (the row takes the
    // enthalpies of formation, at 298.15 K)
    let lat = heat / liquid;
    let nist = l.latent_heat(298.15);
    assert!(
        (lat / nist - 1.0).abs() < 0.015,
        "{lat} J/kg against {nist}"
    );
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_vapour_given_by_its_numbers_meets_the_library() {
    // methanol: the NIST WebBook Antoine equation of Ambrose and Sprake
    // (1970, 288 to 357 K) and values at 25 °C
    let l = &liquids::METHANOL;
    let y = fraction(l, 290.0, 2.0);
    let lib = settle(
        "methanol",
        &vapour_box("CH3OH", 290.0, y, "liquid_density = 794.0"),
    );
    let given = settle(
        "methanol_given",
        &vapour_box(
            "CH3OH",
            290.0,
            y,
            "liquid_density = 794.0\n[fog.liquid_properties]\n\
             antoine = [5.20409, 1581.341, -33.50]\nsurface_tension = 0.0221\n\
             critical_temperature = 512.6\nspecific_heat = 2531.0\nlatent_heat = 1.168e6",
        ),
    );
    eprintln!("library {lib:?}, given {given:?}");
    for (k, band) in [(0, 0.03), (2, 0.01), (3, 0.03)] {
        assert!((given[k] / lib[k] - 1.0).abs() < band, "{lib:?} {given:?}");
    }
    // (the number follows the exponential of the nucleation barrier)
    let n = given[1] / lib[1];
    assert!((0.3..3.0).contains(&n), "droplets {n}");
}

#[test]
fn the_liquid_records_carry_the_latent_heat_of_the_library() {
    let db = foehncraft_flow::species::database();
    for (v, name) in LIBRARY {
        let l = liquids::by_name(name).unwrap();
        let (gas, liq) = (db[v].kernel(), db[&format!("{v}(L)")].kernel());
        assert!((gas.molar_mass / l.molar_mass - 1.0).abs() < 1e-4, "{v}");
        for f in [0.1, 0.5, 0.9] {
            let t = l.t_min + f * (l.tb - l.t_min);
            let r = 8.314_462_618 * t / gas.molar_mass;
            let lat = (gas.h_over_rt(t) - liq.h_over_rt(t)) * r;
            let e = lat / l.latent_heat(t) - 1.0;
            assert!(e.abs() < 0.022, "{v} at {t} K: {e}");
        }
    }
}

#[test]
fn the_reader_checks_the_vapour_and_its_liquid() {
    let refused = |text: &str| -> String {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        assert_eq!(diag::of_error(&e).code.to_string(), "FOG001", "{e:#}");
        format!("{e:#}")
    };
    let hep = |fog: &str| vapour_box("NC7H16", 250.0, 0.02, fog);
    let case = FlowCase::from_toml(&hep(""), &dir()).unwrap();
    let f = case.fog.as_ref().unwrap();
    assert_eq!(f.liquid(), "NC7H16(L)");
    assert!(matches!(f.liquid_law(), Some(FogLiquid::Library(1))));
    assert!((f.rho_l() - 679.5).abs() < 1.0, "{}", f.rho_l());
    // a vapour without a liquid, then with its numbers
    let ethane = |fog: &str| vapour_box("C2H6", 150.0, 0.1, fog);
    let m = refused(&ethane(""));
    assert!(m.contains("liquid_properties"), "{m}");
    let props = "[fog.liquid_properties]\nantoine = [3.93835, 659.739, -16.719]\n\
                 surface_tension = 0.0225\ncritical_temperature = 305.3\n\
                 specific_heat = 2350.0\ntemperature = 150.0";
    let m = refused(&ethane(props));
    assert!(m.contains("liquid_density"), "{m}");
    let good = format!("liquid_density = 584.0\n{props}");
    let c = FlowCase::from_toml(&ethane(&good), &dir()).unwrap();
    let r = &c.species.as_ref().unwrap().records["C2H6(L)"];
    let gas = foehncraft_flow::species::database()["C2H6"].kernel();
    let lat = (gas.h_over_rt(150.0) - r.kernel().h_over_rt(150.0)) * 8.314_462_618 * 150.0
        / gas.molar_mass;
    // 0.54 MJ/kg at 150 K (NIST WebBook)
    assert!((lat / 5.4e5 - 1.0).abs() < 0.04, "{lat}");
    // an Antoine equation in another unit
    let m = refused(&ethane(&good.replace("3.93835", "39.3835")));
    assert!(m.contains("antoine"), "{m}");
    // hygroscopic nuclei take up water, not heptane
    let nuclei = "[[fog.nuclei]]\nname = \"a\"\nnumber = 1e9\nmedian_radius = 5e-8\n";
    let m = refused(&hep(&format!("{nuclei}kappa = 0.6")));
    assert!(m.contains("water"), "{m}");
    let insoluble = format!("{nuclei}kappa = 0.0\ncontact_angle = 10.0");
    assert!(FlowCase::from_toml(&hep(&insoluble), &dir()).is_ok());
    // the built-in Mie table is that of water
    let m = refused(&hep("[fog.optics]"));
    assert!(m.contains("water"), "{m}");
    assert!(FlowCase::from_toml(&hep("[fog.optics]\nmodel = \"geometric\""), &dir()).is_ok());
}

/// A box open at one end: lean hydrogen and air at 1400 K in its left
/// quarter, which ignites within 0.1 ms and pushes on the rest: air at 290 K
/// with three times its saturation of water.
const REACTING: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.04, 0.01, 0.01]
cells = [16, 1, 1]

[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas" }
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.8e-5

[fluid]
material = "gas"
temperature = 290.0
operating_pressure = 101325.0
pressure_values = "gauge"

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = "if(x < 0.01, 1400.0, 290.0)"
density = "variable"

[species]
names = ["H2", "H", "O", "O2", "OH", "H2O", "HO2", "H2O2", "O3", "AR", "H2O(L)", "N2"]
initial = { mass_fractions = { H2 = "if(x < 0.01, 0.002, 0.0)", O2 = 0.22, H2O = "if(x < 0.01, 0.0, 0.036)" } }
diffusion = "schmidt"
schmidt = 0.7
properties = "mixture"

[chemistry]
mechanism = "konnov-h2"
min_temperature = 600.0

[fog]
factor = 1e12

[boundary.xmin]
type = "wall"
[boundary.xmin.energy]
heat_flux = 0.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "symmetry"
[boundary.ymax]
type = "symmetry"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[time]
scheme = "bdf1"
time_step = 2e-5
end_time = 2e-3

[solver]
tolerance = 1e-10
max_iterations = 300
outer_iterations = 30
outer_tolerance = 1e-9

[verification]
require_convergence = false
"#;

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn hydrogen_burns_and_fog_forms_in_the_same_steps() {
    let case = FlowCase::from_toml(REACTING, &dir()).unwrap();
    let o = out("reacting");
    let _ = std::fs::remove_dir_all(&o);
    run(&case, "reacting", &o, |_| {}).unwrap();
    // both act in the same steps, from the first one on
    let first = |f: &str| -> Vec<f64> {
        let csv = std::fs::read_to_string(o.join(f)).unwrap();
        let l = csv
            .lines()
            .find(|l| l.starts_with(|c: char| c.is_ascii_digit()))
            .unwrap();
        l.split(',')
            .map(|v| v.parse().unwrap_or(f64::NAN))
            .collect()
    };
    let (chem, fog) = (first("chemistry.csv"), first("fog.csv"));
    assert!(chem[2] > 0.0 && fog[1] > 0.0, "{chem:?} {fog:?}");
    // the liquid and the elements are kept, and the first law with the sum
    // of the two heats in its row
    let (worst, n) = elements(&o);
    let r = last_row(&o.join("fog.csv"));
    eprintln!("elements {worst:e} ({n}), fog {r:?}");
    assert!(n >= 3 && worst < 1e-9, "{n} elements, {worst:e}");
    // (without the kinetic energy that the coarse mesh dissipates, a row of
    // its own)
    let gap = first_law(&o, "**Balance**")
        - first_law(
            &o,
            "inside, not summed: numerical dissipation (kinetic, in the balance)",
        );
    let heat = first_law(&o, "reaction heat release");
    eprintln!("first law {gap} J of {heat} J");
    assert!(
        heat > 0.01 && (gap / heat).abs() < 1e-3,
        "first law {gap} J of {heat} J"
    );
    assert!(r[4] > 0.0 && r[5] > 0.0);
}

#[test]
fn the_reader_refuses_fog_where_the_chemistry_has_no_liquid() {
    let with = |s: &str| {
        REACTING.replace(
            "min_temperature = 600.0",
            &format!("min_temperature = 600.0\n{s}"),
        )
    };
    let code = |text: &str| {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        (diag::of_error(&e).code.to_string(), format!("{e:#}"))
    };
    assert!(FlowCase::from_toml(REACTING, &dir()).is_ok());
    let flame =
        with("interaction = \"flame-speed\"\n[chemistry.deflagration]\nlaminar_speed = 1.0");
    let (c, m) = code(&flame);
    assert_eq!(c, "FOG001", "{m}");
    // another species outside the mechanism is still refused
    let (c, m) = code(&REACTING.replace("\"H2O(L)\", ", "\"H2O(L)\", \"CO2\", "));
    assert!(
        c != "FOG001" && m.contains("CO2") && !m.contains("H2O(L)"),
        "{c} {m}"
    );
}
