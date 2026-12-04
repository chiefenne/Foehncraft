//! Phase-change interfaces (heat pipes, D401): `[interfaces.<name>]
//! phase_change`, with a wick of one temperature and a vapour of variable
//! density beside the liquid (stage MF-B).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn text() -> String {
    std::fs::read_to_string(cases().join("heat_pipe_flat_slab.toml"))
        .unwrap()
        .replace("\r\n", "\n")
}

fn run_text(text: &str, name: &str) -> FlowReport {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = std::env::temp_dir().join(format!("foehncraft_hp_{name}_{}", std::process::id()));
    let r = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    r
}

/// The flat heat pipe: 1 W enters at the evaporator and leaves at the
/// condenser as latent heat; evaporation and condensation balance; the
/// operating point follows from the load and the condenser; the liquid
/// returns through the wick with the pressure drop of Darcy's law; the
/// vapour is an ideal gas at the saturation pressure.
#[test]
fn flat_heat_pipe_carries_the_heat_as_latent_heat() {
    let r = run_text(&text(), "slab");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let p = &s.phase_change[0];
    assert_eq!(p.faces, 100);
    // mass: what evaporates condenses
    assert!(
        (p.evaporation - p.condensation).abs() < 1e-9 * p.evaporation,
        "{p:?}"
    );
    // heat: 50 kW/m² on 20 mm × 1 mm; the wall and the wick conduct a
    // little of it along the pipe
    assert!(p.heat > 0.98 && p.heat < 1.0, "{}", p.heat);
    // the operating point: the condenser needs 1 W / (1500 W/(m² K) × 30
    // mm²) = 22.2 K above the air at 300 K, plus the wall and the wick
    let t = p.saturation_temperature;
    assert!(t > 322.2 && t < 322.6, "{t}");
    let p_sat = foehncraft_kernels::steam::p_sat(t);
    assert!((p.saturation_pressure / p_sat - 1.0).abs() < 1e-12);
    // the interface follows the local vapour pressure by some 10 mK
    let [lo, hi] = p.interface_temperature;
    assert!(lo < t && hi > t && hi - lo < 0.1, "{lo} {hi}");
    // the vapour: ρ = p M/(R T) at the saturation pressure
    let d = s.density.as_ref().unwrap();
    let vap = d
        .fluids
        .iter()
        .find(|f| f.fluid.contains("vapour"))
        .unwrap();
    let rho = p.saturation_pressure * 0.01801528 / (8.31446261815324 * t);
    assert!((vap.rho_min / rho - 1.0).abs() < 2e-3, "{vap:?} {rho}");
    // Darcy: Δp = μ ṁ L_eff/(ρ K A) with L_eff between the middles of the
    // evaporator and the condenser, μ of the water at 330 K
    let mu = 4.89e-4;
    let darcy = mu * p.evaporation * 0.075 / (988.3 * 1.0e-11 * 0.0005 * 0.001);
    assert!(
        (p.liquid_pressure_drop / darcy - 1.0).abs() < 0.03,
        "{} vs {darcy}",
        p.liquid_pressure_drop
    );
    // the vapour: plane Poiseuille flow of the half channel, 3 μ ū L/h²,
    // with some inertia on top
    let u = p.evaporation / (rho * 0.001 * 0.001);
    let poiseuille = 3.0 * 1.05e-5 * u * 0.075 / 1.0e-6;
    assert!(
        p.vapour_pressure_drop > poiseuille && p.vapour_pressure_drop < 1.4 * poiseuille,
        "{} vs {poiseuille}",
        p.vapour_pressure_drop
    );
    // the capillary pressure the wick holds is the sum of the two drops
    // between the wettest and the driest point, below the limit 2σ/r
    assert!(p.capillary_pressure > p.liquid_pressure_drop);
    assert!(p.capillary_use.unwrap() < 1.0);
    // the heat balance closes with the latent heat as an exchange
    let e = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let b = |n: &str| {
        e.boundaries
            .iter()
            .find(|b| b.boundary == n)
            .unwrap()
            .heat_flow
            .unwrap()
    };
    assert!((b("ymin").abs() - 1.0).abs() < 1e-9);
    assert!(
        (b("condenser").abs() - 1.0).abs() < 1e-6,
        "{}",
        b("condenser")
    );
}

/// The kinetic resistance of the interface (Schrage): a small
/// accommodation coefficient adds a resistance on the liquid side, so the
/// evaporator runs warmer for the same heat.
#[test]
fn kinetic_resistance_warms_the_evaporator() {
    let wall_max = |t: &str, name: &str| {
        let r = run_text(t, name);
        let s = &r.solves[0];
        assert!(s.converged);
        let e = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
        (
            e.boundaries
                .iter()
                .find(|b| b.boundary == "ymin")
                .unwrap()
                .mean,
            s.phase_change[0].heat,
        )
    };
    let (t_eq, q_eq) = wall_max(&text(), "kin0");
    let with = text().replace(
        "pore_radius = 40e-6 }",
        "pore_radius = 40e-6, accommodation = 0.03 }",
    );
    assert!(with.contains("accommodation"), "the case line changed");
    let (t_kin, q_kin) = wall_max(&with, "kin1");
    assert!(t_kin > t_eq + 0.01, "{t_kin} vs {t_eq}");
    assert!((q_kin - q_eq).abs() < 0.01);
}

/// The liquid side comes first.
#[test]
fn vapour_side_first_is_refused() {
    let t = text().replace(
        "regions = [\"wick\", \"core\"]",
        "regions = [\"core\", \"wick\"]",
    );
    let e = FlowCase::from_toml(&t, &cases())
        .and_then(|c| {
            run(
                &c,
                "refused",
                &std::env::temp_dir().join("foehncraft_hp_refused"),
                |_| {},
            )
        })
        .expect_err("refused");
    let code = diag::of_error(&e).code.to_string();
    assert_eq!(code, "CHT004", "{e:#}");
}

/// A pipe whose heat leaves through a given flux has no temperature level
/// of its own: `saturation_temperature` gives it, and the run is accepted
/// without a temperature or convection boundary (THM002).
#[test]
fn fixed_saturation_temperature_gives_the_level_of_a_flux_cooled_pipe() {
    // 50 kW/m² on 20 mm in, the same heat out on the 30 mm of the condenser
    let flux = text()
        .replace(
            "heat_transfer_coefficient = 1500.0\nambient_temperature = 300.0",
            "heat_flux = -33333.333333333336",
        )
        .replace(
            "phase_change = { pore_radius = 40e-6 }",
            "phase_change = { pore_radius = 40e-6, saturation_temperature = 325.0 }",
        );
    assert!(flux.contains("saturation_temperature"));
    let r = run_text(&flux, "flux");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let p = &s.phase_change[0];
    assert_eq!(p.saturation_temperature, 325.0);
    assert!(
        (p.evaporation - p.condensation).abs() < 1e-8 * p.evaporation,
        "{p:?}"
    );
    assert!(p.heat > 0.98 && p.heat < 1.0, "{}", p.heat);
    let [lo, hi] = p.interface_temperature;
    assert!(lo < 325.0 && hi > 325.0 && hi - lo < 0.1, "{lo} {hi}");
    // without the level the same case has no way to fix its temperature
    let open = flux.replace(", saturation_temperature = 325.0", "");
    let err = FlowCase::from_toml(&open, &cases()).unwrap_err();
    assert!(
        format!("{err:#}").contains("no way for the heat to leave"),
        "{err:#}"
    );
}

/// The flat pipe in 3D: a closed box pipe with a wick of two layers on all
/// sides, a CPU (7.5 W) and a GPU (12.5 W) on the half model and a cooled
/// condenser. The two layers are one liquid part, the screen faces the
/// vapour.
#[test]
fn flat_heat_pipe_in_3d_with_a_wick_of_two_layers() {
    let text = std::fs::read_to_string(cases().join("heat_pipe_flat_3d.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let r = run_text(&text, "box3d");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let p = &s.phase_change[0];
    assert_eq!((p.liquid.as_str(), p.vapour.as_str()), ("screen", "core"));
    assert_eq!(p.faces, 752);
    assert!(
        (p.evaporation - p.condensation).abs() < 1e-9 * p.evaporation,
        "{p:?}"
    );
    // 20 W, nearly all of it as latent heat
    assert!(p.heat > 19.9 && p.heat < 20.0, "{}", p.heat);
    // the condenser needs 20 W / (3000 W/(m² K) × 350 mm²) = 19 K above
    // the air at 308 K, plus the wall and the wick
    let t = p.saturation_temperature;
    assert!(t > 330.0 && t < 333.0, "{t}");
    // the wick holds the load
    let used = p.capillary_use.unwrap();
    assert!(used > 0.1 && used < 0.4, "{used}");
    assert!(p.vapour_pressure_drop > 150.0 && p.vapour_pressure_drop < 400.0);
    assert!(p.liquid_pressure_drop > 200.0 && p.liquid_pressure_drop < 450.0);
}
