//! Evaporating sprays (SP4, SP5; checks of
//! `docs/requirements/step28-sprays.md`).
//!
//! - The books of a transient evaporating duct: the ledger pairs (vapour,
//!   momentum, heat) are zero to the bit, the parcel accounts (mass,
//!   momentum, enthalpy) and the mass account of the gas close to
//!   round-off, and the vapour the gas receives is the liquid the parcels
//!   lose (D244, D254 (1)).
//! - V28.1 with evaporation: the same bits on 1 and 4 threads.
//! - The setting check: the vapour the liquid names must be a species of
//!   the case.

use foehncraft_flow::case::{FlowCase, run};
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "foehncraft_evaporation_{name}_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

/// The evaporating duct of the examples, coarser and shorter.
fn duct(end: f64) -> String {
    std::fs::read_to_string(examples().join("spray_evaporation.toml"))
        .unwrap()
        .replace("cells = [100, 20, 1]", "cells = [40, 8, 1]")
        .replace("end_time = 0.4", &format!("end_time = {end}"))
        .replace("write_every = 50", "write_every = 0")
        .replace(
            "[solver.scalar]",
            "[output]\nvtkhdf = false\nwall_csv = false\n\n[solver.scalar]",
        )
}

struct Books {
    pairs: Vec<(u32, f64)>,
    /// (quantity, region, relative imbalance)
    accounts: Vec<(String, String, f64)>,
    gas_vapour: f64,
    evaporated: f64,
    csv: String,
    /// Largest relative imbalance of the gas mass of a step.
    step_mass: f64,
    /// The `gas + liquid` first law over the run: (balance less the
    /// numerical dissipation of the kinetic energy) over its scale, and the
    /// latent heat listed inside (J).
    gas_liquid: Option<(f64, f64)>,
}

fn go(name: &str, text: &str) -> Books {
    let d = out(name);
    let case = FlowCase::from_toml(text, &examples()).unwrap();
    let r = run(&case, name, &d, |_| {}).unwrap();
    let s = r.solves.last().unwrap();
    let bal = s.balance.as_ref().expect("balance");
    let run = bal.run.as_ref().expect("run ledger");
    let pairs = run.pairs.iter().map(|p| (p.pair, p.residual)).collect();
    let accounts = run
        .ledger
        .iter()
        .map(|a| (a.quantity.clone(), a.region.clone(), a.relative))
        .collect();
    let term = |q: &str, t: &str| {
        run.ledger
            .iter()
            .find(|a| a.quantity == q && a.region == "parcels")
            .and_then(|a| a.terms.iter().find(|x| x.name == t))
            .map_or(f64::NAN, |x| x.value)
    };
    let evaporated = -term("parcel mass", "to the gas");
    let gas_vapour = run
        .ledger
        .iter()
        .find(|a| a.quantity == "mass" && a.region == "domain")
        .and_then(|a| a.terms.iter().find(|x| x.name == "spray vapour"))
        .map_or(f64::NAN, |x| x.value);
    let gas_liquid = bal
        .first_law_run
        .iter()
        .find(|f| f.region == foehncraft_flow::first_law::GAS_LIQUID)
        .map(|f| {
            let scale = [
                f.e_in,
                f.e_out,
                f.e_source.abs(),
                f.e_work.abs(),
                f.storage.abs(),
            ]
            .into_iter()
            .fold(0.0, f64::max);
            let latent = f
                .rows
                .iter()
                .filter(|r| r.name == foehncraft_flow::balance::names::SPRAY_LATENT)
                .map(|r| r.value)
                .sum::<f64>();
            ((f.balance - f.numerical_dissipation) / scale, latent)
        });
    let csv = std::fs::read_to_string(d.join("spray.csv"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    let table = std::fs::read_to_string(d.join("balance.csv")).unwrap();
    let mut rows = table.lines().filter(|l| !l.starts_with('#'));
    let col = rows
        .next()
        .unwrap()
        .split(',')
        .position(|h| h == "mass_relative")
        .expect("mass_relative");
    let step_mass = rows
        .map(|l| l.split(',').nth(col).unwrap().parse::<f64>().unwrap().abs())
        .fold(0.0, f64::max);
    let _ = std::fs::remove_dir_all(&d);
    Books {
        pairs,
        accounts,
        gas_vapour,
        evaporated,
        csv,
        step_mass,
        gas_liquid,
    }
}

/// The duct with the dense-spray terms of D316: the exchange spread over a
/// sphere of 20 mm and the liquid taking its room from an ideal gas.
fn dense_duct(end: f64) -> String {
    let text = duct(end)
        .replace("\r\n", "\n")
        .replace(
            "[energy]\ninitial = 573.15\n",
            "[energy]\ninitial = 573.15\ndensity = \"variable\"\n",
        )
        .replace(
            "[fluid]\ndensity = 0.6\nviscosity = 2.9e-5\nspecific_heat = 1045.0\nconductivity = 0.045\n",
            "[materials.gas]\nkind = \"gas\"\nmolar_mass = 0.0287\ndensity = { form = \
             \"ideal-gas\", source = \"ideal gas\" }\nviscosity = 2.9e-5\nspecific_heat = 1045.0\n\
             conductivity = 0.045\n\n[fluid]\nmaterial = \"gas\"\ntemperature = 573.15\n",
        )
        .replace(
            "max_passes = 8\n",
            "max_passes = 8\nspreading_radius = 0.02\nliquid_volume = \"displaces-gas\"\n",
        );
    assert!(text.contains("spreading_radius") && text.contains("\"variable\""));
    text
}

fn check_books(b: &Books) {
    // vapour 2805, momentum 2801 to 2803, heat 2804
    for id in [2801, 2802, 2803, 2804, 2805] {
        let r = b.pairs.iter().find(|p| p.0 == id).map(|p| p.1);
        assert_eq!(r, Some(0.0), "pair {id}: {r:?}");
    }
    for q in [
        "parcel mass",
        "parcel momentum x",
        "parcel momentum y",
        "parcel enthalpy",
    ] {
        let a = b
            .accounts
            .iter()
            .find(|a| a.0 == q && a.1 == "parcels")
            .unwrap_or_else(|| panic!("no account {q}"));
        assert!(a.2.abs() < 1e-12, "{q}: relative imbalance {:e}", a.2);
    }
    assert!(b.evaporated > 0.0, "nothing evaporated");
    assert_eq!(b.gas_vapour, b.evaporated);
    // the first law of gas and liquid together (`properties = "fluid"`):
    // closed to the round-off of the heat account, with the latent heat of
    // the evaporation listed inside
    let (rel, latent) = b.gas_liquid.expect("a gas + liquid first law");
    eprintln!("gas + liquid first law over the run: relative {rel:e}, latent heat {latent:e} J");
    assert!(rel.abs() < 1e-6, "gas + liquid relative imbalance {rel:e}");
    assert!(latent > 0.0, "latent heat {latent}");
}

#[test]
fn the_evaporating_duct_closes_its_books() {
    let b = go("books", &duct(0.04));
    check_books(&b);
    let m = b
        .accounts
        .iter()
        .find(|a| a.0 == "mass" && a.1 == "domain")
        .unwrap();
    assert!(m.2.abs() < 1e-9, "gas mass: relative imbalance {:e}", m.2);
}

#[test]
fn the_dense_duct_closes_its_books() {
    // enough outer iterations for the density of a step to settle: the
    // account of a step closes with the density the continuity was solved
    // with
    let text = dense_duct(0.04).replace(
        "[solver]\n",
        "[solver]\nouter_iterations = 12\nouter_tolerance = 1e-12\n",
    );
    let b = go("dense", &text);
    check_books(&b);
    eprintln!(
        "largest imbalance of the gas mass of a step {:e}",
        b.step_mass
    );
    assert!(b.step_mass < 1e-5, "gas mass of a step: {:e}", b.step_mass);
}

#[test]
fn the_dense_duct_gives_the_same_bits_on_any_number_of_threads() {
    let text = dense_duct(0.02);
    let runs: Vec<String> = [1, 4]
        .iter()
        .map(|&n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
                .install(|| go(&format!("dense{n}"), &text).csv)
        })
        .collect();
    assert!(runs[0].contains("liquid_share_max"));
    assert_eq!(runs[0], runs[1]);
}

#[test]
fn evaporation_gives_the_same_bits_on_any_number_of_threads() {
    let text = duct(0.02);
    let runs: Vec<String> = [1, 4]
        .iter()
        .map(|&n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
                .install(|| go(&format!("threads{n}"), &text).csv)
        })
        .collect();
    assert!(runs[0].lines().count() > 5);
    assert_eq!(runs[0], runs[1]);
}

#[test]
fn evaporation_needs_a_vapour_species_of_the_case() {
    // the liquid names a vapour the case does not solve
    let text = duct(0.02).replace(
        "names = [\"H2O\", \"O2\", \"N2\"]",
        "names = [\"CO2\", \"O2\", \"N2\"]",
    );
    let text = text.replace("H2O = 0.005", "CO2 = 0.005");
    let e = FlowCase::from_toml(&text, &examples())
        .and_then(|c| run(&c, "novapour", &out("novapour"), |_| {}).map(|_| ()))
        .expect_err("a case without the vapour species was accepted");
    assert!(e.to_string().contains("H2O"), "{e}");
}

#[test]
fn the_ecn_diagnostics_are_written_per_step() {
    // [spray.ecn] (D315) on the duct: the 2D duct is seen along z; the
    // vapour threshold lies above the 0.005 of the incoming air (a Windows
    // checkout has CRLF line ends: normalise before matching a line)
    let text = duct(0.04).replace("\r\n", "\n").replace(
        "\n[spray.evaporation]\n",
        "\n[spray.ecn]\nplv = [1e-8, 1e-7]\nbin = 5e-3\nline_of_sight = [0.0, 0.0, 1.0]\n\
         vapour_fraction = 0.0052\n\n[spray.evaporation]\n",
    );
    assert!(text.contains("[spray.ecn]"), "the table was not inserted");
    let b = go("ecn", &text);
    let mut lines = b.csv.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |n: &str| {
        head.iter()
            .position(|h| *h == n)
            .unwrap_or_else(|| panic!("no column {n} in {head:?}"))
    };
    let (l1, l2, v, far) = (
        col("nozzle.liquid_length_1_m"),
        col("nozzle.liquid_length_2_m"),
        col("nozzle.vapour_penetration_m"),
        col("nozzle.farthest_m"),
    );
    let last: Vec<f64> = b
        .csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|x| x.parse().unwrap_or(f64::NAN))
        .collect();
    // the smaller threshold is reached farther out, both within the liquid:
    // the interpolation towards the empty bin after the tip reaches at most
    // the centre of that bin, 1.5 bins (of 5 mm) past the farthest parcel
    assert!(last[l2] > 0.0, "{}", b.csv);
    assert!(last[l1] >= last[l2], "{} < {}", last[l1], last[l2]);
    assert!(
        last[l1] <= last[far] + 7.5e-3,
        "{} beyond {}",
        last[l1],
        last[far]
    );
    // the vapour reaches past the nozzle and stays in the duct (0.9 m to
    // the outlet)
    assert!(last[v] > 0.0 && last[v] < 0.9, "{}", last[v]);
}

/// 9.12 mg of n-dodecane at 363 K into 182.4 mg of nitrogen at 900 K and
/// 6 MPa in one cell with an outlet; the surface law `LAW`.
const HOT_BOX: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [0.02, 0.02, 0.02]
cells = [1, 1, 1]
[fluid]
density = 22.8
viscosity = 3.9e-5
specific_heat = 1153.0
conductivity = 0.0613
pressure_values = "gauge"
operating_pressure = 6.0e6
[initial]
velocity = [0.0, 0.0, 0.0]
[energy]
initial = 900.0
[species]
names = ["NC12H26", "N2"]
initial = { mass_fractions = { NC12H26 = 0.0, N2 = 1.0 } }
diffusion = "schmidt"
schmidt = { NC12H26 = 2.2, N2 = 0.7 }
[boundary.xmin]
type = "slip-wall"
[boundary.xmax]
type = "slip-wall"
[boundary.ymin]
type = "slip-wall"
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.zmin]
type = "slip-wall"
[boundary.zmax]
type = "slip-wall"
[output]
vtkhdf = false
wall_csv = false
[time]
scheme = "bdf1"
time_step = 1e-4
end_time = 1e-2
[spray.liquid]
library = "n-dodecane"
temperature = 363.0
vapour = "NC12H26"
[[spray.injector]]
name = "cloud"
position = [0.01, 0.01, 0.01]
direction = [1.0, 0.0, 0.0]
speed = 0.01
mass_flow = 9.12e-2
diameter = 1e-5
parcels_per_second = 1e6
start = 0.0
end = 1e-4
[spray.evaporation]
model = "abramzon-sirignano"
equilibrium = "LAW"
[spray.evaporation.peng_robinson]
ambient = { N2 = 1.0 }
[spray.coupling]
mode = "two-way"
passes = "converged"
tolerance = 1e-8
max_passes = 20
[solver]
tolerance = 1e-10
max_iterations = 300
[verification]
require_convergence = false
"#;

#[test]
fn both_surface_laws_cool_the_gas_alike() {
    // the liquid evaporates whole in both runs, from one temperature into
    // one ideal gas: the first law gives one gas temperature, whatever heat
    // the parcels took on the way (D312). The gas took the enthalpy of its
    // vapour from the latent heat of the Peng-Robinson surface, zero in gas
    // above the critical mixing temperature (651 K), and ended 19 K hotter
    let end = |law: &str| -> f64 {
        let d = out(&format!("box_{law}"));
        let case = FlowCase::from_toml(&HOT_BOX.replace("LAW", law), Path::new(".")).unwrap();
        let r = run(&case, law, &d, |_| {}).unwrap();
        let s = r.solves.last().unwrap();
        let sp = s.spray.as_ref().unwrap();
        assert!(sp.in_flow_kg < 1e-12, "{law}: {} kg left", sp.in_flow_kg);
        let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
        let _ = std::fs::remove_dir_all(&d);
        0.5 * (t.min + t.max)
    };
    let (pr, raoult) = (end("peng-robinson"), end("raoult"));
    eprintln!("gas at the end: Peng-Robinson surface {pr} K, Raoult's law {raoult} K");
    // 71.5 K of cooling; the paths differ a little through the outflow
    assert!((pr - raoult).abs() < 0.2, "{pr} K against {raoult} K");
    assert!(raoult > 820.0 && raoult < 835.0, "{raoult}");
}
