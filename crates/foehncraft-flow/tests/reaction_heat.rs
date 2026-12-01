//! The heat release of a reacting flow as its own row of the first-law
//! summary: the piloted methane jet flame with the eddy dissipation model
//! (`jet_flame_edm_wd2.toml`, 300 iterations). The case has no heater, so
//! `heat sources` is zero and all of E_source's heat is the row
//! `reaction heat release`. In this mixture case the row is the standard heat of
//! reaction, which the sensible enthalpy of the mixture at the boundaries
//! balances; the energy rows' −Σ h_i(T) ω_i is listed inside.

use foehncraft_flow::balance::names;
use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::first_law::{CSV_HEAD, Group};
use std::path::Path;

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn jet_flame_lists_the_reaction_heat_on_its_own() {
    let cases = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
    let text = std::fs::read_to_string(cases.join("jet_flame_edm_wd2.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace("max_iterations = 2000", "max_iterations = 300");
    let case = FlowCase::from_toml(&text, &cases).unwrap();
    let dir = std::env::temp_dir().join(format!("foehncraft_reaction_heat_{}", std::process::id()));
    let rep = run(&case, "jet_flame", &dir, |_| {}).unwrap();
    let s = &rep.solves[0];
    let bal = s.balance.as_ref().unwrap();
    let f = &bal.first_law[0];
    assert_eq!(f.region, "domain");
    let rows = |n: &str| -> Vec<f64> {
        f.rows
            .iter()
            .filter(|r| r.group == Group::Source && r.name == n)
            .map(|r| r.value)
            .collect()
    };
    let reaction = rows(names::REACTION_HEAT);
    assert_eq!(reaction.len(), 1, "{f:?}");
    let q = reaction[0];
    assert!(q > 0.0, "the flame releases heat: {q}");
    assert_eq!(f.e_reaction, q);
    // no heater: what is left in `heat sources` is zero
    let other = rows(names::HEAT_SOURCES);
    assert_eq!(other.len(), 1);
    assert!(other[0].abs() <= 1e-9 * q, "{other:?} of {q}");
    // the split only regroups: E_source is the heat of the energy solve
    let e = s
        .scalars
        .iter()
        .find_map(|x| x.energy.as_ref())
        .expect("energy balance");
    assert_eq!(e.reaction, Some(q));
    // E_source of the summary is the energy solve's source plus the other
    // volume rows (the viscous dissipation that leaves the kinetic energy,
    // the pressure dilatation), which the solve's source does not hold
    let other_src: f64 = f
        .rows
        .iter()
        .filter(|r| {
            r.group == Group::Source
                && r.name != names::HEAT_SOURCES
                && r.name != names::REACTION_HEAT
        })
        .map(|r| r.value)
        .sum();
    assert!(
        (f.e_source - e.source - other_src).abs() <= 1e-9 * q.abs().max(1.0),
        "{f:?}"
    );
    // the row is the standard heat of reaction −Σ h°_f ω V of the mixture;
    // the energy rows take −Σ h_i(T) ω V, listed inside, against the
    // chemistry's (the steady eddy dissipation model takes it linear in Y
    // at each refresh, the chemistry at the renewal: close, not equal)
    let rows_q = e.reaction_energy_rows.expect("mixture case");
    let chem = s.chemistry.as_ref().unwrap().heat_release;
    eprintln!(
        "reaction heat release: standard {q:.6e} W, energy rows {rows_q:.6e} W, chemistry {chem:.6e} W"
    );
    assert!((rows_q / chem - 1.0).abs() < 0.05, "{rows_q} {chem}");
    assert!((q / rows_q - 1.0).abs() < 0.05, "{q} {rows_q}");
    assert!(
        f.rows
            .iter()
            .any(|r| r.group == Group::Internal && r.value == rows_q)
    );
    // balance.csv: the reaction column filled, the header as the summary's
    let csv = std::fs::read_to_string(dir.join("balance.csv")).unwrap();
    let head = csv.lines().find(|l| l.starts_with("iteration")).unwrap();
    assert!(head.ends_with(CSV_HEAD), "{head}");
    let cols: Vec<&str> = head.split(',').collect();
    let k = cols.iter().position(|c| *c == "E_source_reaction").unwrap();
    let last: Vec<&str> = csv.lines().last().unwrap().split(',').collect();
    let v: f64 = last[k].parse().unwrap();
    assert!((v / q - 1.0).abs() < 1e-12, "{v} {q}");
    // flow.md: the row in the first-law table
    let md = std::fs::read_to_string(dir.join("flow.md")).unwrap();
    assert!(md.contains("| reaction heat release |"), "flow.md");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The energy equation of a mixture is corrected to its sensible enthalpy
/// h_s(T, Y) (the h-form of D150 for mixtures): the transient laminar
/// methane flame (`flame_methane_air_jl4.toml`, 400 steps of 5 µs) closes its
/// first-law balance in the last step and over the run; the temperature form
/// alone (`mixture_enthalpy = false`) misses close to 1 %.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn laminar_flame_closes_its_first_law_balance_in_h_s() {
    let cases = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
    let text = std::fs::read_to_string(cases.join("flame_methane_air_jl4.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let run_with = |on: bool| {
        let t = text.replace(
            "density = \"variable\"\n\n[species]",
            &format!("density = \"variable\"\nmixture_enthalpy = {on}\n\n[species]"),
        );
        assert_ne!(t, text, "the [energy] table of the case");
        let case = FlowCase::from_toml(&t, &cases).unwrap();
        let dir =
            std::env::temp_dir().join(format!("foehncraft_mixture_h_{on}_{}", std::process::id()));
        let rep = run(&case, "flame", &dir, |_| {}).unwrap();
        let bal = rep.solves[0].balance.clone().unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        (bal.first_law[0].relative, bal.first_law_run[0].relative)
    };
    let (step, whole) = run_with(true);
    eprintln!("h_s form: last step {step:.3e}, run {whole:.3e}");
    assert!(step.abs() < 1e-5, "last step {step}");
    assert!(whole.abs() < 1e-4, "run {whole}");
    let (step_t, whole_t) = run_with(false);
    eprintln!("temperature form: last step {step_t:.3e}, run {whole_t:.3e}");
    assert!(step_t.abs() > 1e-3, "the temperature form alone: {step_t}");
}
