//! Moist porous matrices (sugar drying baseline, `crate::moisture`): the
//! liquid of the matrix evaporates into the humid gas, mass and heat kept.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::porous_energy::PorousHeat;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let dir = std::env::temp_dir().join(format!(
        "foehncraft_porous_moisture_{name}_{}",
        std::process::id()
    ));
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

fn porous(rep: &FlowReport) -> PorousHeat {
    rep.solves[0]
        .scalars
        .iter()
        .find_map(|x| x.energy.as_ref())
        .expect("an energy balance")
        .porous[0]
        .clone()
}

/// The vapour mass fraction of the gas (min, max).
fn vapour(rep: &FlowReport) -> (f64, f64) {
    let s = rep.solves[0]
        .scalars
        .iter()
        .find(|x| x.name == "Y_H2O")
        .expect("the vapour");
    (s.min, s.max)
}

/// A closed box filled with a moist matrix (GAB) and humid air at rest,
/// both at 300 K.
fn box_case(end: f64, initial: f64) -> String {
    format!(
        r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.1, 0.1, 0.01]
cells = [4, 4, 1]
zones = [{{ name = "bed", lower = [0.0, 0.0, 0.0], upper = [0.1, 0.1, 0.01] }}]

[materials.grain]
kind = "solid"
description = "a moist granular matrix (chosen values)"
density = 1500.0
specific_heat = 1200.0
conductivity = 0.2

[fluid]
density = 1.2
viscosity = 1.8e-5
specific_heat = 1005.0
conductivity = 0.026

[regions.bed]
kind = "porous"
zones = ["bed"]
[regions.bed.porous]
viscous = 1.0e6
porosity = 0.5
solid = "grain"
heat_transfer_coefficient = 20.0
specific_area = 150.0
solid_initial = 300.0
source = "chosen values"
[regions.bed.porous.moisture]
initial = {initial}
isotherm = {{ model = "gab", monolayer = 0.06, c = 10.0, k = 0.9 }}

[species]
names = ["H2O", "O2", "N2"]
initial = {{ mole_fractions = {{ H2O = 0.005, O2 = 0.209, N2 = 0.786 }} }}
properties = "fluid"

[energy]
initial = 300.0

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

[solver.energy]
tolerance = 1e-13

[time]
scheme = "bdf1"
time_step = 0.1
end_time = {end}

[solver]
outer_iterations = 30
outer_tolerance = 1e-14

[verification]
require_convergence = false

[output]
wall_csv = false
"#
    )
}

/// The box comes to sorption equilibrium: the gas holds the vapour of the
/// matrix's activity at its temperature, the liquid lost by the matrix is
/// the vapour gained by the gas, and the heat balance closes.
#[test]
fn a_moist_bed_in_a_closed_box_reaches_sorption_equilibrium() {
    let x0 = 0.15;
    let rep = run_case(&box_case(6.0, x0), "box");
    let p = porous(&rep);
    let (ylo, yhi) = vapour(&rep);
    assert!(yhi - ylo < 1e-9, "the box is not uniform: {ylo} {yhi}");
    // the start vapour: x = 0.005 in air
    let mw = 0.018_015_268;
    let mair = 0.209 * 0.031_998 + 0.786 * 0.028_014 + 0.005 * mw;
    let y0 = 0.005 * mw / mair;
    let gas = 1.2 * 0.1 * 0.1 * 0.01;
    let dry = 0.5 * 1500.0 * 0.1 * 0.1 * 0.01;
    let liquid = p.liquid.expect("the liquid of the bed");
    // the gas of the closed box at constant density takes the vapour S_v
    // with its dilution, ρ V dY/dt = S_v (1 − Y): the bed gave
    // ρ V ln((1 − Y₀)/(1 − Y)) in the limit of small steps; the backward
    // Euler steps sum ΔY/(1 − Yⁿ⁺¹) instead, a few 10⁻⁴ less here, where
    // the first steps raise Y by a fifth of its rise each
    let given = dry * x0 - liquid;
    let taken = gas * ((1.0 - y0) / (1.0 - yhi)).ln();
    assert!(
        (given - taken).abs() < 2e-3 * taken,
        "water not kept: the bed gave {given}, the gas took {taken}"
    );
    // equilibrium: Y = Y_s(X, T_s) of the GAB isotherm (free water above
    // the isotherm's top here, a_w = 1)
    let x = p.moisture_mean.unwrap();
    let a = foehncraft_kernels::sorption::gab_activity(x, 0.06, 10.0, 0.9);
    let ys = foehncraft_kernels::sorption::surface_fraction(a, p.matrix_mean, 101_325.0, 0.028_965);
    assert!((yhi - ys).abs() < 1e-3 * ys, "Y {yhi} against Y_s {ys}");
    assert!(p.vapour.unwrap().abs() < 1e-9, "still drying: {p:?}");
    // the gas took its vapour and the matrix cooled by the latent heat
    assert!(yhi > 2.0 * y0, "{yhi}");
    assert!(given > 0.0);
    assert!(p.matrix_mean < 300.0, "{p:?}");
    let e = rep.solves[0]
        .scalars
        .iter()
        .find_map(|x| x.energy.as_ref())
        .unwrap();
    // the balance books the enthalpy h(T) S_c of the added gas mass as
    // leaving through the outlets with it (the non-conservative form, as
    // for an evaporating spray); a closed box at constant density has no
    // outlet, so that term (≈ 10⁻⁹ W here) is the whole imbalance
    let hsc = 1005.0 * (p.gas_mean - 298.15) * p.vapour.unwrap();
    assert!(
        (e.imbalance - hsc).abs() < 1e-4 * e.storage.unwrap().abs(),
        "heat balance: {e:?}"
    );
    // the matrix closes on its own: the heat from the gas and the latent
    // heat against its storage, to the convergence of the outer
    // iterations (10⁻⁵ here)
    let fl = &rep.solves[0].balance.as_ref().unwrap().first_law;
    let m = fl
        .iter()
        .find(|f| f.region == "bed matrix")
        .unwrap_or_else(|| panic!("no block of the matrix: {fl:?}"));
    assert_eq!(m.energy, "thermal");
    assert!(
        m.rows.iter().any(|r| r.name == "bed moisture: latent heat"),
        "{m:?}"
    );
    assert!(m.balance.abs() < 1e-4 * m.scale, "{m:?}");
}

/// A dry matrix (X = 0) takes up vapour from the humid gas: condensation
/// by the same law, the moisture never negative.
#[test]
fn a_dry_bed_takes_up_vapour() {
    let rep = run_case(&box_case(3.0, 0.0), "dry");
    let p = porous(&rep);
    assert!(p.moisture_mean.unwrap() > 0.0, "{p:?}");
    assert!(p.moisture_min.unwrap() >= 0.0, "{p:?}");
    assert!(
        p.matrix_mean > 300.0,
        "condensation heats the matrix: {p:?}"
    );
}

/// The batch bed of the gallery (air in and out through the faces of the
/// layer), its first 40 s: the water the bed gives the gas stands in the
/// mass account as the `bed moisture` source, so the mass of the run
/// closes (before, the 1.9 g of a whole batch stood there as imbalance,
/// BAL002).
#[test]
fn the_batch_bed_books_its_vapour_in_the_mass_account() {
    let text = std::fs::read_to_string(cases().join("porous_sugar_batch_bed.toml"))
        .unwrap()
        .replace("end_time = 300.0", "end_time = 40.0")
        .replace("fields_times = [20.0, 45.0, 70.0]", "fields_times = []");
    let rep = run_case(&text, "batch");
    let b = rep.solves[0].balance.as_ref().expect("a balance");
    let run = b.run.as_ref().expect("the balance of the run");
    let mass = run
        .accounts
        .iter()
        .find(|a| a.quantity == "mass" && a.terms.iter().any(|t| t.name == "bed moisture"))
        .expect("a bed moisture row in the mass account");
    let given: f64 = mass
        .terms
        .iter()
        .filter(|t| t.name == "bed moisture")
        .map(|t| t.value)
        .sum();
    // about 0.11 g per kg of sugar and second over 40 s, 0.19 kg of sugar
    assert!(given > 5e-4 && given < 1.2e-3, "bed moisture {given} kg");
    assert!(
        run.mass.relative.abs() < 1e-6,
        "mass of the run: {:?}",
        run.mass
    );
}
