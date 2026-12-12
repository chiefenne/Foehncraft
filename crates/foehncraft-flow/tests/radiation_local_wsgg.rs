//! The weighted sum of grey gases from the local H₂O and CO₂ of every cell
//! (step 35, BFB-3c): `[radiation.gas] composition = "local"` takes the
//! mole fractions from the species fields, and κ_j and a_j of each cell
//! from its own molar ratio (Bordbar, Węcel & Hyppänen 2014, Table 1).
//!
//! The slabs are one radiation call on the start fields (one outer
//! iteration): an isothermal gas at 1500 K between two open boundaries,
//! black and cold. For layers of different composition the flux that
//! leaves each side is exact, Σ_j Σ_layers 2 a_j,i σT⁴ (E₃(τ_j,a) −
//! E₃(τ_j,b)), τ_j,a and τ_j,b the optical depths of grey gas j from the
//! side to the near and the far face of layer i.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_radiation::exact::expint;
use foehncraft_radiation::wsgg::{self, Mixture};
use std::path::{Path, PathBuf};

const SIGMA: f64 = 5.670_374_419e-8;
const T_GAS: f64 = 1500.0;
/// Molar masses of H₂O, CO₂ and N₂ (kg/mol).
const W: [f64; 3] = [18.01528e-3, 44.0095e-3, 28.0134e-3];
/// Slab thickness (m), cells across it, depth and width (m).
const L: f64 = 1.0;
const AREA: f64 = 0.05 * 0.01;

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_radiation_local_wsgg_{name}_{}",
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

/// A gas at rest at 1500 K, 1 m thick between two open boundaries (`ymin`,
/// `ymax`, black at 0 K), periodic in x; the species H₂O, CO₂ and N₂ with
/// the mass fractions `y_h2o`, `y_co2` (numbers or expressions of y) and
/// the `[radiation.gas]` lines `gas`. One outer iteration: one radiation
/// call on the start fields.
fn slab(y_h2o: &str, y_co2: &str, gas: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.05, {L}, 0.01]
cells = [2, 40, 1]
[fluid]
material = "test-gas"
[materials.test-gas]
kind = "gas"
description = "a test gas of constant properties"
density = 0.3
viscosity = 4.0e-5
specific_heat = 1100.0
conductivity = 1.0e-6
[energy]
initial = {T_GAS}
temperature_dependent = false
[species]
names = ["H2O", "CO2", "N2"]
properties = "fluid"
initial = {{ mass_fractions = {{ H2O = "{y_h2o}", CO2 = "{y_co2}" }} }}
[radiation]
regions = ["fluid"]
bundles = 400000
interval = 1
average = 1
[radiation.gas]
model = "wsgg"
coefficients = "bordbar2014"
{gas}
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin.energy]
temperature = {T_GAS}
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymax.energy]
temperature = {T_GAS}
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
max_iterations = 1
[output]
vtkhdf = false
wall_csv = false
"#
    )
}

/// The mole fractions of H₂O and CO₂ of mass fractions in N₂.
fn mixture(y_h2o: f64, y_co2: f64) -> Mixture {
    let n = [y_h2o / W[0], y_co2 / W[1], (1.0 - y_h2o - y_co2) / W[2]];
    let s: f64 = n.iter().sum();
    Mixture {
        x_h2o: n[0] / s,
        x_co2: n[1] / s,
        pressure: wsgg::ATM,
    }
}

/// The exact flux (W/m²) that leaves the side at y = 0 of an isothermal
/// slab of layers (mixture, thickness) from that side on, between cold
/// black boundaries.
fn exact_flux(layers: &[(Mixture, f64)]) -> f64 {
    let model = wsgg::by_name("bordbar2014").unwrap();
    let eb = SIGMA * T_GAS.powi(4);
    let mut q = 0.0;
    for j in 1..=model.gases() {
        let mut tau = 0.0;
        for (m, d) in layers {
            let k = model.absorption(m)[j - 1];
            let a = model.weights(m, T_GAS)[j];
            let next = tau + k * d;
            q += 2.0 * a * eb * (expint(3, tau) - expint(3, next));
            tau = next;
        }
    }
    q
}

/// The power (W) that leaves through each open boundary, from the energy
/// ledger.
fn leaving(r: &FlowReport, boundary: &str) -> f64 {
    let t = r.solves[0]
        .scalars
        .iter()
        .find(|s| s.name == "temperature")
        .unwrap();
    t.energy
        .as_ref()
        .unwrap()
        .radiation_out
        .iter()
        .find(|o| o.boundary == boundary)
        .map(|o| o.power)
        .unwrap()
}

/// A step at y = 0.5 m held exactly at the cell centres.
fn step(lower: f64, upper: f64) -> String {
    let d = upper - lower;
    let sign = if d < 0.0 { "-" } else { "+" };
    format!(
        "{lower} {sign} {}*0.5*(1 + tanh((y - 0.5)/1.0e-9))",
        d.abs()
    )
}

/// Two layers of different molar ratio (an H₂O-rich lower half, M_r ≈ 3.7,
/// and a CO₂-rich upper half, M_r ≈ 0.27): the flux that leaves each side
/// within 1 % of the exact sum of grey gases of the layered slab; the
/// record gives the range of the ratio and no held cell.
#[test]
fn layered_slab_matches_the_exact_sum_of_grey_gases() {
    let (lo, hi) = ((0.12, 0.08), (0.02, 0.18));
    let case = slab(
        &step(lo.0, hi.0),
        &step(lo.1, hi.1),
        "composition = \"local\"",
    );
    let r = run_case(&case, "layered");
    let (ml, mh) = (mixture(lo.0, lo.1), mixture(hi.0, hi.1));
    let q_lo = exact_flux(&[(ml, 0.5), (mh, 0.5)]);
    let q_hi = exact_flux(&[(mh, 0.5), (ml, 0.5)]);
    let (p_lo, p_hi) = (leaving(&r, "ymin") / AREA, leaving(&r, "ymax") / AREA);
    let rad = r.solves[0].radiation.as_ref().unwrap();
    let local = rad.spectral.as_ref().unwrap().local.as_ref().unwrap();
    eprintln!(
        "local WSGG, layered slab: q(ymin) {p_lo:.0} (exact {q_lo:.0}), q(ymax) {p_hi:.0} \
         (exact {q_hi:.0}) W/m²; ratio {:.3} to {:.3}, held {} {}",
        local.ratio[0], local.ratio[1], local.ratio_held, local.fractions_held
    );
    assert!(
        (p_lo / q_lo - 1.0).abs() < 0.01,
        "ymin {p_lo} against {q_lo}"
    );
    assert!(
        (p_hi / q_hi - 1.0).abs() < 0.01,
        "ymax {p_hi} against {q_hi}"
    );
    // the two sides differ: the side of the H₂O-rich layer is not the other
    assert!((q_lo / q_hi - 1.0).abs() > 0.02, "{q_lo} {q_hi}");
    assert!((local.ratio[0] - mh.ratio()).abs() < 1e-4 * mh.ratio());
    assert!((local.ratio[1] - ml.ratio()).abs() < 1e-4 * ml.ratio());
    assert_eq!(
        (local.ratio_held, local.fractions_held, local.transparent),
        (0, 0, 0)
    );
    assert!(rad.ledger_closed);
}

/// Fresh air (no H₂O and no CO₂) in the lower half: κ = 0 there, no NaN;
/// the flux on that side is the one of the upper layer seen through a
/// transparent gas, and the record counts the transparent cells.
#[test]
fn fresh_air_is_transparent() {
    let case = slab(&step(0.0, 0.1), &step(0.0, 0.15), "composition = \"local\"");
    let r = run_case(&case, "fresh_air");
    let gas = mixture(0.1, 0.15);
    let air = Mixture {
        x_h2o: 0.0,
        x_co2: 0.0,
        pressure: wsgg::ATM,
    };
    let q_lo = exact_flux(&[(air, 0.5), (gas, 0.5)]);
    let p_lo = leaving(&r, "ymin") / AREA;
    let rad = r.solves[0].radiation.as_ref().unwrap();
    let local = rad.spectral.as_ref().unwrap().local.as_ref().unwrap();
    eprintln!(
        "local WSGG, fresh air below: q(ymin) {p_lo:.0} (exact {q_lo:.0}) W/m²; transparent \
         cells {}",
        local.transparent
    );
    assert!(
        p_lo.is_finite() && (p_lo / q_lo - 1.0).abs() < 0.01,
        "{p_lo} against {q_lo}"
    );
    assert_eq!(local.transparent, 40);
    assert!(local.x_h2o[0] == 0.0 && local.x_co2[0] == 0.0);
    assert!(rad.gas.is_finite());
}

/// A homogeneous gas: the local composition gives the uniform result of the
/// same mole fractions within the noise of the bundles, and `composition =
/// "uniform"` is the default, bit for bit.
#[test]
fn local_of_a_homogeneous_gas_is_the_uniform_gas() {
    let m = mixture(0.1, 0.12);
    let local = run_case(
        &slab("0.1", "0.12", "composition = \"local\""),
        "homogeneous",
    );
    let uniform_keys = format!("x_h2o = {}\nx_co2 = {}", m.x_h2o, m.x_co2);
    let uniform = run_case(&slab("0.1", "0.12", &uniform_keys), "uniform");
    let given = run_case(
        &slab(
            "0.1",
            "0.12",
            &format!("{uniform_keys}\ncomposition = \"uniform\""),
        ),
        "uniform_given",
    );
    let exact = exact_flux(&[(m, L)]);
    let (pl, pu, pg) = (
        leaving(&local, "ymin") / AREA,
        leaving(&uniform, "ymin") / AREA,
        leaving(&given, "ymin") / AREA,
    );
    eprintln!("homogeneous gas: local {pl:.1}, uniform {pu:.1}, exact {exact:.1} W/m²");
    assert!((pl / pu - 1.0).abs() < 0.01, "{pl} against {pu}");
    assert!((pl / exact - 1.0).abs() < 0.01, "{pl} against {exact}");
    // the default is the uniform composition, bit for bit
    assert_eq!(pu.to_bits(), pg.to_bits());
    let ru = uniform.solves[0].radiation.as_ref().unwrap();
    let rg = given.solves[0].radiation.as_ref().unwrap();
    assert_eq!(ru.gas.to_bits(), rg.gas.to_bits());
    assert!(ru.spectral.as_ref().unwrap().local.is_none());
}

/// What is refused: the local composition beside given mole fractions,
/// with a look-up table model, and without H₂O and CO₂ among the species.
#[test]
fn local_composition_settings_are_checked() {
    let base = slab("0.1", "0.1", "composition = \"local\"");
    let (code, msg) = refused(&base.replace(
        "composition = \"local\"",
        "composition = \"local\"\nx_h2o = 0.1",
    ));
    assert!(code == "RAD001" && msg.contains("x_h2o"), "{code}: {msg}");
    let (code, msg) = refused(&base.replace("model = \"wsgg\"", "model = \"fsck\""));
    assert!(
        code.starts_with("RAD") && msg.contains("local"),
        "{code}: {msg}"
    );
    let no_gases = base
        .replace(
            "names = [\"H2O\", \"CO2\", \"N2\"]",
            "names = [\"O2\", \"N2\"]",
        )
        .replace("H2O = \"0.1\", CO2 = \"0.1\"", "O2 = \"0.23\"");
    let (code, msg) = refused(&no_gases);
    assert!(code == "RAD001" && msg.contains("H2O"), "{code}: {msg}");
}
