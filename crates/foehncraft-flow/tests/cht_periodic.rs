//! Periodic conjugate heat transfer (D109 (1), D112, D194): periodic pairs
//! through solid regions, the heat-flux mode of the energy equation with a
//! bulk temperature, and a mass-flow drive per fluid part.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::scalar::ScalarSummary;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_cht_periodic_{name}_{}",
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

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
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

/// Two concentric pipes with an air gap at rest on an axisymmetric wedge:
/// three fluids (two driven with their own heat-flux pairs, the gap a
/// closed periodic region) and three solids. The radial heat flow is the
/// one of the series of the developed laminar resistances, Nu = 48/11 in
/// the pipe and 5.7776 on the heated inner wall of the annulus: 28.73 W/m.
#[test]
fn concentric_pipes_pass_the_series_heat_flow() {
    let r = run_case(
        &text("cht_concentric_pipes_periodic.toml"),
        "concentric_pipes",
    );
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.solves[0].converged);
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    // per metre of pipe: the 5° wedge of a 20 mm module
    let per_metre = 360.0 / 5.0 / 0.02;
    let q = b("interface-gap-inner_tube").heat_flow.unwrap() * per_metre;
    assert!((q - 28.73).abs() < 0.01 * 28.73, "q' = {q} W/m");
    // the same heat through every layer, none into the insulation
    for n in [
        "interface-inner_tube",
        "interface-gap-outer_tube",
        "interface-oil-outer_tube",
    ] {
        let h = b(n).heat_flow.unwrap().abs() * per_metre;
        assert!((h - q).abs() < 1e-3 * q, "{n}: {h} W/m");
    }
    assert!(b("interface-oil-shell").heat_flow.unwrap().abs() * per_metre < 1e-5 * q);
    // the given bulk temperatures
    assert!((b("xmin").mixed_mean.unwrap() - 360.0).abs() < 1e-9);
    assert!((b("oil_a").mixed_mean.unwrap() - 300.0).abs() < 1e-9);
}

/// A laminar channel between two conducting slabs, heated from outside,
/// one pair across the fluid and both slabs: Nu = 140/17 of the uniformly
/// heated channel, the slabs conduct the flux straight through, the jump
/// carries out the heat of the walls and the bulk temperature is the
/// given one.
#[test]
fn walled_channel_takes_the_developed_nusselt_number() {
    let r = run_case(&text("cht_channel_walls_periodic.toml"), "walls");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.solves[0].converged);
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    // the bulk temperatures: 300 K at xmin, Δ = 0.4 W / 100 W/K higher at xmax
    let (ta, tb) = (b("xmin").mixed_mean.unwrap(), b("xmax").mixed_mean.unwrap());
    assert!((ta - 300.0).abs() < 1e-9, "{ta}");
    assert!((tb - ta - 4e-3).abs() < 1e-6, "{tb} {ta}");
    // Nu with the interface temperature at xmin (the module mean less Δ/2)
    let tw = b("interface-lower").mean - 2e-3;
    let nu = 2.0 * 1.0 / (1.0 * (tw - ta));
    assert!((nu / (140.0 / 17.0) - 1.0).abs() < 0.01, "Nu = {nu}");
    // the slab: q t / k = 20 mK
    let ds = b("ymin").mean - b("interface-lower").mean;
    assert!((ds - 0.02).abs() < 2e-4, "{ds}");
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-8, "{e:?}");
    assert!((e.convection + 0.4).abs() < 1e-9, "{e:?}");
}

/// The heat of the walled channel put in other ways: as a volume source
/// in each slab (the interface flux stays uniform, so Nu is the same) and
/// as a heat flux that grows along x with the same total. Q counts both,
/// so the jump and the ledger are those of the plain flux walls.
#[test]
fn sources_and_expression_fluxes_count_in_the_jump() {
    let base = text("cht_channel_walls_periodic.toml");
    let walls = "[boundary.ymin.energy]\nheat_flux = 1.0\n";
    let sources = base
        .replace(walls, "")
        .replace("[boundary.ymax.energy]\nheat_flux = 1.0\n", "")
        .replace(
            "[energy]\ninitial = 300.0\n",
            "[energy]\ninitial = 300.0\n[[energy.sources]]\nregion = \"lower\"\npower = 0.2\n\
             [[energy.sources]]\nregion = \"upper\"\npower_density = 5.0\n",
        );
    assert_ne!(sources, base);
    let ramp = base.replace(
        walls,
        "[boundary.ymin.energy]\nheat_flux = \"0.5 + 0.5*x\"\n",
    );
    assert_ne!(ramp, base);
    for (name, text) in [("sources", sources), ("ramp", ramp)] {
        let r = run_case(&text, name);
        assert!(r.failures.is_empty(), "{name}: {:?}", r.failures);
        assert!(r.solves[0].converged, "{name}");
        let t = temperature(&r);
        let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
        let (ta, tb) = (b("xmin").mixed_mean.unwrap(), b("xmax").mixed_mean.unwrap());
        assert!((ta - 300.0).abs() < 1e-9, "{name}: {ta}");
        assert!((tb - ta - 4e-3).abs() < 1e-6, "{name}: {tb} {ta}");
        let e = t.energy.as_ref().unwrap();
        assert!(e.relative < 1e-8, "{name}: {e:?}");
        if name == "sources" {
            let tw = b("interface-lower").mean - 2e-3;
            let nu = 2.0 / (tw - ta);
            assert!((nu / (140.0 / 17.0) - 1.0).abs() < 0.01, "Nu = {nu}");
        }
    }
}

/// Water and oil on the two sides of a steel plate, each with its own
/// periodic pair, drive and heat-flux mode: each drive gives its own mass
/// flow (the parabolic profile needs 12 μ U / h² of each fluid), and the
/// heat through the plate is the series value U A ΔT_b with the fully
/// developed h = 5.385 k / (2h) of each side.
#[test]
fn two_fluids_take_their_own_drives_and_jumps() {
    let r = run_case(&text("cht_two_fluids_periodic.toml"), "two");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let oil = s.periodic.iter().find(|p| p.from == "oil_a").unwrap();
    let water = s.periodic.iter().find(|p| p.from == "xmin").unwrap();
    assert!((oil.mass_flow / 1.7e-4 - 1.0).abs() < 1e-9);
    assert!((water.mass_flow / 1.9931e-4 - 1.0).abs() < 1e-9);
    let beta_oil = 12.0 * 0.005 * 0.1 / 0.002f64.powi(2);
    assert!(
        (oil.driving_force / beta_oil - 1.0).abs() < 0.05,
        "{}",
        oil.driving_force
    );
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    assert!((b("xmin").mixed_mean.unwrap() - 340.0).abs() < 1e-9);
    assert!((b("oil_a").mixed_mean.unwrap() - 300.0).abs() < 1e-9);
    let q = -b("interface-plate").heat_flow.unwrap();
    // water k at 320 K (the material's curve), the oil and plate constant
    let kw = 0.6368;
    let u = 1.0 / (0.004 / (5.385 * kw) + 0.0005 / 15.0 + 0.004 / (5.385 * 0.13));
    let dtb = 40.0 - 0.5 * (b("oil_b").mixed_mean.unwrap() - 300.0)
        + 0.5 * (b("xmax").mixed_mean.unwrap() - 340.0);
    let q_ref = u * 1e-5 * dtb;
    assert!((q / q_ref - 1.0).abs() < 0.02, "Q = {q}, series {q_ref}");
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-6, "{e:?}");
}

/// The heat-flux mode needs a bulk temperature, a periodic side, and a
/// part whose heat does not follow its level.
#[test]
fn periodic_energy_conditions_are_checked() {
    let base = text("cht_channel_walls_periodic.toml");
    let no_bulk = base.replace(
        "bulk_temperature = 300.0           # K, the bulk temperature at x = 0\n",
        "",
    );
    let (code, msg) = refused(&no_bulk);
    assert_eq!(code, "THM010", "{msg}");
    let wall = base.replace(
        "[boundary.ymin.energy]\nheat_flux = 1.0",
        "[boundary.ymin.energy]\nperiodic = \"heat-flux\"\nbulk_temperature = 300.0",
    );
    let (code, msg) = refused(&wall);
    assert_eq!(code, "THM003", "{msg}");
    let fixed = base.replace(
        "[boundary.ymin.energy]\nheat_flux = 1.0",
        "[boundary.ymin.energy]\ntemperature = 310.0",
    );
    let (code, msg) = refused(&fixed);
    assert_eq!(code, "THM010", "{msg}");
    assert!(msg.contains("periodic pairs of their own"), "{msg}");
}
