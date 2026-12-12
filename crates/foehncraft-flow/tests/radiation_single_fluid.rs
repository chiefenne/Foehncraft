//! Thermal radiation in a case without solid regions (step 35, BFB-3a,
//! D460): the radiating gas fills the flow's own mesh and its walls are
//! the boundaries of the mesh, each with its emissivity and its thermal
//! condition (a temperature, a flux, adiabatic, a convection condition).
//!
//! References: the exact grey slab (Heaslet and Warming 1965), the
//! conduction–radiation slab (Viskanta and Grosh 1962), both through
//! `foehncraft_radiation::exact`, and the surface balance of two black
//! plates across a transparent gas, σ (T₁⁴ − T_w⁴) = q_out(T_w).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::scalar::ScalarSummary;
use std::path::{Path, PathBuf};

const SIGMA: f64 = 5.670_374_419e-8;

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_radiation_single_fluid_{name}_{}",
        std::process::id()
    ))
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = out(name);
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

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

fn temperature(r: &FlowReport) -> &ScalarSummary {
    r.solves[0]
        .scalars
        .iter()
        .find(|s| s.name == "temperature")
        .unwrap()
}

/// A gas at rest between two walls 0.1 m apart (`ymin` below, `ymax`
/// above), periodic in x, one cell deep in z: no solid region. `kappa` the
/// grey absorption coefficient, `k` the conductivity, `lower` and `upper`
/// the `[boundary.<wall>.energy]` lines of the two walls, `radiation`
/// extra `[radiation]` keys.
fn slab(kappa: f64, k: f64, lower: &str, upper: &str, radiation: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.02, 0.1, 0.01]
cells = [2, 20, 1]
[fluid]
material = "grey-gas"
[materials.grey-gas]
kind = "gas"
description = "a grey test gas"
density = 0.3
viscosity = 4.0e-5
specific_heat = 1100.0
conductivity = {k}
absorption_coefficient = {kappa}
[energy]
initial = 750.0
temperature_dependent = false
[radiation]
regions = ["fluid"]
emissivity.ymin = 1.0
emissivity.ymax = 1.0
{radiation}
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
{lower}
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
{upper}
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-8
max_iterations = 2000
[solver.energy]
relaxation = 1.0
tolerance = 1e-12
max_iter = 200
[output]
vtkhdf = false
wall_csv = false
"#
    )
}

/// The exact case of R1a without solids: a grey gas of κ L = 1 in
/// radiative equilibrium between black walls at 1000 K and 500 K. The net
/// flux is Ψ σ (T₁⁴ − T₂⁴), Ψ = 0.55341 (Heaslet and Warming 1965); the gas
/// keeps nothing and the walls take what they lose out of the domain.
#[test]
fn grey_slab_without_solids_reaches_radiative_equilibrium() {
    let case = slab(
        10.0,
        1.0e-6,
        "temperature = 1000.0",
        "temperature = 500.0",
        "bundles = 100000\ninterval = 5\naverage = 10",
    );
    let r = run_case(&case, "equilibrium");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    assert!(rad.ledger_closed);
    let w = |n: &str| rad.walls.iter().find(|w| w.name == n).unwrap();
    let (lo, hi) = (w("ymin"), w("ymax"));
    let psi = hi.net / hi.area / (SIGMA * (1000f64.powi(4) - 500f64.powi(4)));
    eprintln!(
        "single-fluid equilibrium slab: Ψ {psi:.5} (exact 0.55341), walls {:.1} K {:.1} K, \
         gas net {:.3e} W, calls {}, iterations {}",
        lo.temperature, hi.temperature, rad.gas, rad.calls, r.solves[0].iterations
    );
    assert!((lo.temperature - 1000.0).abs() < 1e-9 && (hi.temperature - 500.0).abs() < 1e-9);
    assert!((psi - 0.55341).abs() < 0.01 * 0.55341, "Ψ {psi}");
    assert!((lo.net + hi.net).abs() < 0.01 * hi.net);
    assert!(rad.gas.abs() < 0.01 * hi.net, "gas {}", rad.gas);
    let e = temperature(&r).energy.as_ref().unwrap();
    assert!(e.relative < 1e-3, "{e:?}");
}

/// The conduction–radiation slab (Viskanta and Grosh 1962) without solids:
/// N = k κ/(4 σ T₁³) = 0.1, κ L = 1, black walls at 1000 K and 500 K. The
/// total flux and its radiative part at the hot wall match the exact
/// solution of the one-dimensional problem.
#[test]
fn conduction_radiation_slab_without_solids_matches_the_exact_solution() {
    let k = 0.4 * SIGMA * 1e9 / 10.0;
    let case = slab(
        10.0,
        k,
        "temperature = 1000.0",
        "temperature = 500.0",
        "bundles = 20000\nerror = 0.005\nmin_bundles = 5000\nmax_bundles = 400000\n\
         interval = 5\nmax_interval = 100\naverage = 10",
    );
    let r = run_case(&case, "conduction_radiation");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    assert!(rad.ledger_closed);
    let ex = foehncraft_radiation::exact::slab_conduction_radiation(1.0, 0.1, 0.5, 400);
    let s1 = SIGMA * 1e12;
    let t = temperature(&r);
    let top = t.boundaries.iter().find(|b| b.boundary == "ymax").unwrap();
    // the conduction into the cold wall plus what the radiation takes there
    let lo = rad.walls.iter().find(|w| w.name == "ymin").unwrap();
    let hi = rad.walls.iter().find(|w| w.name == "ymax").unwrap();
    let q = -top.flux + hi.net / hi.area;
    let q_rad = -lo.net / lo.area;
    eprintln!(
        "single-fluid conduction-radiation slab: q {q:.1} (exact {:.1}) W/m², radiative at \
         the hot wall {q_rad:.1} (exact {:.1}); calls {}, iterations {}",
        ex.flux * s1,
        ex.radiative_hot * s1,
        rad.calls,
        r.solves[0].iterations
    );
    assert!((q - ex.flux * s1).abs() < 0.01 * ex.flux * s1, "q {q}");
    assert!(
        (q_rad - ex.radiative_hot * s1).abs() < 0.02 * ex.radiative_hot * s1,
        "radiative {q_rad}"
    );
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-3, "{e:?}");
}

/// The wall's own thermal condition carries the radiation (D460): a
/// transparent gas of negligible conductivity between a black wall at
/// 1000 K and a black wall with a convection condition h (T_amb − T_w).
/// The surface balance σ (T₁⁴ − T_w⁴) = h (T_w − T_amb) fixes T_w, and the
/// radiation the wall absorbs leaves through its convection condition,
/// not into the gas.
#[test]
fn convection_wall_passes_the_radiation_to_the_outside() {
    let (h, ta) = (50.0, 400.0);
    let case = slab(
        0.0,
        1.0e-6,
        "temperature = 1000.0",
        &format!("heat_transfer_coefficient = {h}\nambient_temperature = {ta}"),
        "bundles = 100000\ninterval = 5\naverage = 10",
    );
    let r = run_case(&case, "convection_wall");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    let hi = rad.walls.iter().find(|w| w.name == "ymax").unwrap();
    // σ (T₁⁴ − T⁴) − h (T − T_amb) = 0 by Newton
    let mut tw: f64 = 700.0;
    for _ in 0..50 {
        let f = SIGMA * (1e12 - tw.powi(4)) - h * (tw - ta);
        let d = -4.0 * SIGMA * tw.powi(3) - h;
        tw -= f / d;
    }
    let t = temperature(&r);
    let top = t.boundaries.iter().find(|b| b.boundary == "ymax").unwrap();
    let q_out = h * (hi.temperature - ta);
    eprintln!(
        "convection wall: T_w {:.2} K (exact {tw:.2} K), absorbed net {:.1} W/m², to the \
         outside {q_out:.1} W/m², conduction into the gas {:.3e} W/m²; calls {}",
        hi.temperature,
        hi.net / hi.area,
        top.flux,
        rad.calls
    );
    assert!(
        (hi.temperature - tw).abs() < 0.005 * (tw - ta),
        "T_w {}",
        hi.temperature
    );
    assert!((hi.net / hi.area - q_out).abs() < 0.01 * q_out);
    // the gas does not take the radiation of the wall
    assert!(top.flux.abs() < 1e-3 * q_out, "{}", top.flux);
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-3, "{e:?}");
}

/// A heated wall (a heat flux into the domain) facing a black wall at
/// 500 K across a transparent gas of negligible conductivity: the wall
/// radiates its flux away, σ (T_w⁴ − T₂⁴) = q₀, so its temperature carries
/// the radiation (the old rule put the absorbed power into the gas cell at
/// the gas temperature).
#[test]
fn flux_wall_radiates_its_heat_away() {
    let q0 = 20_000.0;
    let case = slab(
        0.0,
        1.0e-6,
        &format!("heat_flux = {q0}"),
        "temperature = 500.0",
        "bundles = 100000\ninterval = 5\naverage = 10",
    );
    let r = run_case(&case, "flux_wall");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    let lo = rad.walls.iter().find(|w| w.name == "ymin").unwrap();
    let tw = (500f64.powi(4) + q0 / SIGMA).powf(0.25);
    eprintln!(
        "flux wall: T_w {:.2} K (exact {tw:.2} K), net {:.1} W/m² (exact {:.1}); calls {}",
        lo.temperature,
        lo.net / lo.area,
        -q0,
        rad.calls
    );
    assert!(
        (lo.temperature - tw).abs() < 0.005 * (tw - 500.0),
        "T_w {}",
        lo.temperature
    );
    assert!((lo.net / lo.area + q0).abs() < 0.01 * q0);
}

/// What is refused: a wall without its emissivity, and radiation without
/// the energy equation.
#[test]
fn single_fluid_radiation_settings_are_checked() {
    let case = slab(
        10.0,
        1.0e-6,
        "temperature = 1000.0",
        "temperature = 500.0",
        "bundles = 1000",
    );
    let (code, msg) = refused(&case.replace("emissivity.ymax = 1.0\n", ""));
    assert!(
        code == "RAD001" && msg.contains("emissivity.ymax"),
        "{code}: {msg}"
    );
    let no_energy = case
        .replace(
            "[energy]\ninitial = 750.0\ntemperature_dependent = false\n",
            "",
        )
        .replace("[boundary.ymin.energy]\ntemperature = 1000.0\n", "")
        .replace("[boundary.ymax.energy]\ntemperature = 500.0\n", "")
        .replace(
            "[solver.energy]\nrelaxation = 1.0\ntolerance = 1e-12\nmax_iter = 200\n",
            "",
        );
    let (code, msg) = refused(&no_energy);
    assert!(code == "RAD001" && msg.contains("energy"), "{code}: {msg}");
}
