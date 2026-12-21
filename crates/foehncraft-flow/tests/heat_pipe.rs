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

/// The heat pipe report (HP4, D403) of the flat slab, against hand
/// calculations from the same run: the load and where it enters, R_th and
/// its two ends, k_eq, the lengths and sections of the slab, and the
/// limits by their formulas (Levy's sonic limit, Cotter's entrainment
/// limit, Busse's viscous limit, the capillary limit from the resolved
/// pressure drops).
#[test]
fn heat_pipe_report_of_the_flat_slab() {
    let r = run_text(&text(), "report");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let p = &s.phase_change[0];
    let h = &s.heat_pipe[0];
    // where the heat enters and leaves, found from the sign of the heat
    assert_eq!(h.evaporator, vec!["ymin".to_string()]);
    assert_eq!(h.condenser, vec!["condenser".to_string()]);
    assert!((h.heat_load - 1.0).abs() < 1e-9, "{}", h.heat_load);
    assert!((h.heat_rejected - 1.0).abs() < 1e-6, "{}", h.heat_rejected);
    assert!((h.latent_share - p.heat).abs() < 1e-9);
    // the means of the faces are those of the heat balance
    let e = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let mean = |n: &str| e.boundaries.iter().find(|b| b.boundary == n).unwrap().mean;
    assert!((h.evaporator_temperature - mean("ymin")).abs() < 1e-9);
    assert!((h.condenser_temperature - mean("condenser")).abs() < 1e-9);
    let dt = mean("ymin") - mean("condenser");
    assert!((h.thermal_resistance - dt).abs() < 1e-9);
    let t0 = p.saturation_temperature;
    assert!((h.evaporator_resistance - (mean("ymin") - t0)).abs() < 1e-9);
    assert!(
        (h.evaporator_resistance + h.condenser_resistance - h.thermal_resistance).abs() < 1e-12
    );
    // the middles of the heated 20 mm and of the cooled 30 mm: 75 mm; the
    // slab is 100 mm long, 1.8 mm high and 1 mm deep, the vapour 1 mm
    assert!(
        (h.effective_length - 0.075).abs() < 1e-9,
        "{}",
        h.effective_length
    );
    assert!((h.length - 0.1).abs() < 1e-12);
    assert!((h.cross_section - 1.8e-6).abs() < 1e-15);
    assert!((h.vapour_cross_section - 1.0e-6).abs() < 1e-15);
    let k_eq = 0.075 / (1.8e-6 * dt);
    assert!((h.equivalent_conductivity / k_eq - 1.0).abs() < 1e-9);
    // a bar 250 times as conducting as copper
    assert!(h.equivalent_conductivity > 5e4 && h.equivalent_conductivity < 2e5);
    // the vapour: ρ = p M/(R T) at the saturation state, c_p 1900
    let r_gas = 8.31446261815324 / 0.01801528;
    let rho = p.saturation_pressure / (r_gas * t0);
    let gamma = 1900.0 / (1900.0 - r_gas);
    let sonic = 1.0e-6 * rho * p.latent_heat * (gamma * r_gas * t0 / (2.0 * (gamma + 1.0))).sqrt();
    assert!(
        (h.limits.sonic / sonic - 1.0).abs() < 2e-3,
        "{} vs {sonic}",
        h.limits.sonic
    );
    let sigma = foehncraft_kernels::steam::surface_tension(t0);
    let entrain = 1.0e-6 * p.latent_heat * (sigma * rho / (2.0 * 40e-6)).sqrt();
    let he = h.limits.entrainment.unwrap();
    assert!((he / entrain - 1.0).abs() < 2e-3, "{he} vs {entrain}");
    let viscous = p.saturation_pressure / p.vapour_pressure_drop;
    assert!((h.limits.viscous.unwrap() / viscous - 1.0).abs() < 1e-9);
    let cap = 1.0 / p.capillary_use.unwrap();
    assert!((h.limits.capillary.unwrap() / cap - 1.0).abs() < 1e-9);
    assert_eq!(h.limiting, "capillary");
    assert!((h.limit_use - p.capillary_use.unwrap()).abs() < 1e-9);
    // the vapour speed at the end of the evaporator: plane Poiseuille flow
    // of the half channel, u_max = 1.5 ṁ/(ρ A_v), against the speed of
    // sound √(γ R T); the developing flow adds a little
    let mach = 1.5 * p.evaporation / (rho * 1.0e-6) / (gamma * r_gas * t0).sqrt();
    assert!(
        h.vapour_mach > mach && h.vapour_mach < 1.15 * mach,
        "{} vs {mach}",
        h.vapour_mach
    );
    // the wall: a few tenths of a kelvin from end to end
    assert!(h.uniformity.wall_spread > dt && h.uniformity.wall_spread < 1.0);
    assert!(h.uniformity.evaporator_spread < h.uniformity.wall_spread);
    // no limit warning at 1 W
    assert!(
        !r.warnings.iter().any(|w| w.code == "CHT006"),
        "{:?}",
        r.warnings
    );
}

/// The report of the 3D pipe with the evaporator and the condenser named
/// in the case: the same as found from the sign of the heat; a pipe that
/// carries more than its sonic and entrainment limits warns (CHT006).
#[test]
fn heat_pipe_report_in_3d_and_the_limit_warning() {
    let text = std::fs::read_to_string(cases().join("heat_pipe_flat_3d.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let named = text.replace(
        "phase_change = { pore_radius = 50e-6 }",
        "phase_change = { pore_radius = 50e-6, evaporator = [\"cpu\", \"gpu\"], condenser = [\"condenser\"] }",
    );
    assert!(named.contains("evaporator = ["), "the case line changed");
    let r = run_text(&named, "report3d");
    let s = &r.solves[0];
    assert!(s.converged);
    let h = &s.heat_pipe[0];
    assert_eq!(h.evaporator, vec!["cpu".to_string(), "gpu".to_string()]);
    // (the flux of the GPU is rounded in the case: 12.500002 W)
    assert!((h.heat_load - 20.0).abs() < 1e-5, "{}", h.heat_load);
    assert!(h.latent_share > 0.999);
    // much better than copper, and the GPU end runs hottest
    assert!(
        h.equivalent_conductivity > 5e3,
        "{}",
        h.equivalent_conductivity
    );
    assert!(h.uniformity.wall_range[1] > h.evaporator_temperature);
    assert!(
        h.vapour_mach > 0.01 && h.vapour_mach < 0.2,
        "{}",
        h.vapour_mach
    );
    assert!(h.limit_use < 1.0);
    assert!(
        !r.warnings.iter().any(|w| w.code == "CHT006"),
        "{:?}",
        r.warnings
    );
    // a vapour space of 0.01 mm² chokes: the sonic and the entrainment
    // limits fall below the load (the case key replaces the section the
    // report measures)
    let narrow = named.replace(
        "condenser = [\"condenser\"] }",
        "condenser = [\"condenser\"], vapour_cross_section = 1e-8 }",
    );
    assert!(narrow.contains("vapour_cross_section"));
    let r = run_text(&narrow, "narrow3d");
    let h = &r.solves[0].heat_pipe[0];
    assert!(h.limits.sonic < 20.0 && h.limits.entrainment.unwrap() < 20.0);
    assert_eq!(h.limiting, "entrainment");
    assert!(
        r.warnings.iter().any(|w| w.code == "CHT006"),
        "{:?}",
        r.warnings
    );
    // a boundary the case does not have is refused
    let wrong = named.replace("evaporator = [\"cpu\", \"gpu\"]", "evaporator = [\"chip\"]");
    let e = FlowCase::from_toml(&wrong, &cases())
        .and_then(|c| {
            run(
                &c,
                "wrong",
                &std::env::temp_dir().join("foehncraft_hp_wrong"),
                |_| {},
            )
        })
        .expect_err("refused");
    assert_eq!(diag::of_error(&e).code.to_string(), "CHT004", "{e:#}");
}

/// The load factor of the capillary limit with gravity (HP6): the
/// frictional part f of p_v − p_l scales with the load, the hydrostatic
/// part g does not; the limit is reached where the range of s f + g is
/// 2σ/r.
#[test]
fn capillary_scale_of_friction_and_head() {
    use foehncraft_flow::phase::capillary_scale;
    let f = [0.0, 100.0, 200.0];
    // no gravity: the load can grow by limit / range(f)
    assert!((capillary_scale(&f, &[0.0; 3], 1000.0) - 5.0).abs() < 1e-12);
    // a head along the friction (the evaporator up): (1000 − 100) / 200
    assert!((capillary_scale(&f, &[0.0, 50.0, 100.0], 1000.0) - 4.5).abs() < 1e-12);
    // against it (the evaporator down): 200 s − 100 = 1000
    assert!((capillary_scale(&f, &[100.0, 50.0, 0.0], 1000.0) - 5.5).abs() < 1e-12);
    // a head of the limit or more: the wick cannot lift the liquid at all
    assert_eq!(capillary_scale(&f, &[0.0, 600.0, 1200.0], 1000.0), 0.0);
    // no friction and a small head: no capillary limit
    assert!(capillary_scale(&[0.0; 3], &[0.0, 1.0, 2.0], 1000.0).is_infinite());
}

/// The flat heat pipe of the 3D case tilted by 30 degrees with the chips
/// up (HP6): the water in the wick climbs 90 mm from the condenser to the
/// evaporator. The interface reports the hydrostatic head of the water
/// along it, the capillary use rises by it, and the capillary limit falls
/// as the 1D estimate Q (2σ/r − head) / Δp_friction says. With the chips
/// down the head helps; a coarse wick (2σ/r below the head) cannot lift
/// the water at all and warns CHT005.
#[test]
fn tilted_heat_pipe_lifts_the_water_against_gravity() {
    let tilted = std::fs::read_to_string(cases().join("heat_pipe_flat_3d_tilted.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let flat = std::fs::read_to_string(cases().join("heat_pipe_flat_3d.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let r0 = run_text(&flat, "flat3d");
    let r = run_text(&tilted, "tilted3d");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let (p0, p) = (&r0.solves[0].phase_change[0], &s.phase_change[0]);
    assert_eq!(p0.gravity_head, 0.0);
    // below the capillary limit the dry-out model (HP7, on by default with
    // a pore radius) keeps the wick wet
    assert_eq!((p.dry_fraction, p.saturation_min), (Some(0.0), Some(1.0)));
    // the range of g·x over the face centres of the wick surface is
    // 0.8830 m²/s² (x from 0.7 to 179.3 mm, y from 0.84 to 1.66 mm at the
    // ends), times ρ_l − ρ_v ≈ 984.7 − 0.11 kg/m³
    assert!(
        (p.gravity_head - 869.4).abs() < 0.01 * 869.4,
        "{}",
        p.gravity_head
    );
    // the same load and nearly the same operating point
    assert!((p.heat - p0.heat).abs() < 1e-3 * p0.heat);
    assert!((p.saturation_temperature - p0.saturation_temperature).abs() < 0.05);
    // the head adds to the friction of the flat pipe (the two grow along
    // the pipe together)
    let limit = p.capillary_limit.unwrap();
    let (u0, u) = (p0.capillary_use.unwrap(), p.capillary_use.unwrap());
    let added = (u - u0) * limit;
    assert!(
        (added - p.gravity_head).abs() < 0.05 * p.gravity_head,
        "{u0} {u} {added}"
    );
    // the capillary limit falls from about 91 W to about 60 W, as the 1D
    // estimate Q (2σ/r − head) / Δp_friction of the flat pipe
    let (h0, h) = (&r0.solves[0].heat_pipe[0], &s.heat_pipe[0]);
    let (q0, q) = (h0.limits.capillary.unwrap(), h.limits.capillary.unwrap());
    let estimate = h0.heat_load * (limit - p.gravity_head) / (u0 * limit);
    assert!(q < 0.75 * q0, "{q0} {q}");
    assert!((q - estimate).abs() < 0.05 * estimate, "{q} {estimate}");
    assert_eq!(h.limiting, "capillary");
    // the chips down: the head helps the wick
    let down = tilted.replace(
        "vector = [4.905, -8.4957, 0.0]",
        "vector = [-4.905, -8.4957, 0.0]",
    );
    assert!(down.contains("[-4.905"));
    let rd = run_text(&down, "down3d");
    let hd = &rd.solves[0].heat_pipe[0];
    assert!(hd.limits.capillary.unwrap() > 1.2 * q0, "{hd:?}");
    // a coarse wick: 2σ/r = 2 × 0.066 / 200 µm = 660 Pa, below the head
    // (a wet wick: the dry-out of such a pipe is the test below)
    let coarse = tilted.replace(
        "pore_radius = 50e-6",
        "pore_radius = 200e-6, dry_out = false",
    );
    assert!(coarse.contains("200e-6"));
    let rc = run_text(&coarse, "coarse3d");
    let hc = &rc.solves[0].heat_pipe[0];
    assert_eq!(hc.limits.capillary, Some(0.0));
    assert_eq!(hc.limiting, "capillary");
    assert!(
        rc.warnings.iter().any(|w| w.code == "CHT005"),
        "{:?}",
        rc.warnings
    );
}

/// Dry-out (stage HP7): tilted 60 degrees with the chips up, the 100 µm
/// pores of `heat_pipe_flat_3d_dryout.toml` hold 2σ/r = 1.33 kPa, less
/// than the 1.5 kPa of the climb. The wick drains at the CPU end (Brooks
/// and Corey), the dry surface stops evaporating, and the evaporator runs
/// far hotter than with a wet wick, while the pipe still carries the
/// whole load as latent heat.
#[test]
fn wick_dries_out_where_it_cannot_hold_the_liquid() {
    let dry = std::fs::read_to_string(cases().join("heat_pipe_flat_3d_dryout.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let wet = dry.replace(
        "phase_change = { pore_radius = 100e-6 }",
        "phase_change = { pore_radius = 100e-6, dry_out = false }",
    );
    assert!(wet.contains("dry_out = false"));
    let (rd, rw) = (run_text(&dry, "dryout"), run_text(&wet, "dryout_wet"));
    for r in [&rd, &rw] {
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        assert!(r.solves[0].converged);
        assert!(r.warnings.iter().any(|w| w.code == "CHT005"));
    }
    let (pd, pw) = (&rd.solves[0].phase_change[0], &rw.solves[0].phase_change[0]);
    let (hd, hw) = (&rd.solves[0].heat_pipe[0], &rw.solves[0].heat_pipe[0]);
    // the wet wick knows no dry-out
    assert_eq!((pw.dry_fraction, pw.saturation_min), (None, None));
    // about a fifth of the surface dries (the CPU end), nearly empty
    let share = pd.dry_fraction.unwrap();
    assert!((0.15..0.35).contains(&share), "{share}");
    assert!(pd.saturation_min.unwrap() < 0.1, "{pd:?}");
    // the load still leaves at the condenser, as latent heat
    assert!(
        (hd.heat_rejected - hd.heat_load).abs() < 1e-3 * hd.heat_load,
        "{hd:?}"
    );
    assert!(hd.latent_share > 0.99, "{hd:?}");
    // the CPU end has to pass its heat through the copper to the wet wick:
    // the evaporator runs well over 10 K hotter, the condenser is the same
    assert!(
        hd.evaporator_temperature > hw.evaporator_temperature + 10.0,
        "{} {}",
        hd.evaporator_temperature,
        hw.evaporator_temperature
    );
    assert!((hd.condenser_temperature - hw.condenser_temperature).abs() < 0.5);
    assert!(hd.thermal_resistance > 2.0 * hw.thermal_resistance);
    let w = rd.warnings.iter().find(|w| w.code == "CHT005").unwrap();
    assert!(w.message.contains("drains"), "{}", w.message);
}

/// The keys of the dry-out model are checked before the run.
#[test]
fn dry_out_keys_are_checked() {
    for (key, word) in [
        ("dry_out = true", "needs pore_radius"),
        (
            "pore_radius = 40e-6, residual_saturation = 1.0",
            "residual_saturation",
        ),
        (
            "pore_radius = 40e-6, pore_size_index = 0.0",
            "pore_size_index",
        ),
        (
            "pore_radius = 40e-6, saturation_relaxation = 0.0",
            "saturation_relaxation",
        ),
        (
            "pore_radius = 40e-6, permeability_floor = 0.0",
            "permeability_floor",
        ),
    ] {
        let t = text().replace(
            "phase_change = { pore_radius = 40e-6 }",
            &format!("phase_change = {{ {key} }}"),
        );
        assert!(t.contains(key));
        let e = FlowCase::from_toml(&t, &cases())
            .and_then(|c| {
                run(
                    &c,
                    "refused",
                    &std::env::temp_dir().join("foehncraft_hp_dry_keys"),
                    |_| {},
                )
            })
            .expect_err(key);
        assert!(format!("{e:#}").contains(word), "{key}: {e:#}");
    }
}

/// The boiling limit (stage HP8): the superheat of the wall at the wick
/// against the superheat at which vapour nuclei of radius r_n grow,
/// T_sat(p_l + 2σ/r_n) − T₀. With the default nuclei (0.254 µm) the 3D
/// pipe is far from boiling; with large cavities (20 µm) bubbles would grow
/// at 20 W: the limit falls below the load and CHT006 warns. The radius
/// only enters the report: the temperatures stay the same.
#[test]
fn boiling_limit_from_the_wall_superheat() {
    let t = std::fs::read_to_string(cases().join("heat_pipe_flat_3d.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let r = run_text(&t, "boil3d");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let h = &r.solves[0].heat_pipe[0];
    let b = h.boiling.as_ref().expect("the boiling limit");
    // under the GPU, on the wall of the powder
    assert!((0.035..0.050).contains(&b.at[0]), "{b:?}");
    assert!((b.at[1] - 0.25e-3).abs() < 1e-9, "{b:?}");
    // 2σ/r_n with σ(T₀) of water, 0.0665 N/m: 0.524 MPa
    assert!((b.nucleation_pressure / 5.24e5 - 1.0).abs() < 0.01, "{b:?}");
    // the limit is the load times the ratio of the two superheats
    let q = h.limits.boiling.unwrap();
    let ratio = b.nucleation_superheat / b.wall_superheat;
    assert!((q - h.heat_load * ratio).abs() < 1e-9 * q, "{q} {ratio}");
    assert!((100.0..400.0).contains(&q), "{q}");
    assert!(h.nucleation_use.unwrap() < 0.1, "{h:?}");
    assert_eq!(h.limiting, "capillary");
    assert!(r.warnings.iter().all(|w| w.code != "CHT006"));
    // large cavities
    let coarse = t.replace(
        "phase_change = { pore_radius = 50e-6 }",
        "phase_change = { pore_radius = 50e-6, nucleation_radius = 2e-5 }",
    );
    assert!(coarse.contains("nucleation_radius"));
    let rc = run_text(&coarse, "boil3d_coarse");
    let hc = &rc.solves[0].heat_pipe[0];
    let bc = hc.boiling.as_ref().unwrap();
    assert!(
        (bc.wall_superheat - b.wall_superheat).abs() < 1e-9,
        "{bc:?}"
    );
    assert!(hc.limits.boiling.unwrap() < hc.heat_load, "{hc:?}");
    assert!(hc.nucleation_use.unwrap() > 1.0, "{hc:?}");
    assert_eq!(hc.limiting, "boiling");
    let w = rc
        .warnings
        .iter()
        .find(|w| w.code == "CHT006")
        .expect("CHT006");
    assert!(w.message.contains("boiling"), "{}", w.message);
    // the radius is checked
    let bad = text().replace(
        "phase_change = { pore_radius = 40e-6 }",
        "phase_change = { pore_radius = 40e-6, nucleation_radius = 0.0 }",
    );
    let e = FlowCase::from_toml(&bad, &cases())
        .and_then(|c| {
            run(
                &c,
                "refused",
                &std::env::temp_dir().join("foehncraft_hp_boil_keys"),
                |_| {},
            )
        })
        .expect_err("refused");
    assert!(format!("{e:#}").contains("nucleation_radius"), "{e:#}");
}

/// GPU (stage HP9): heat pipes and porous regions of one temperature
/// (`effective_conductivity`) pass the case checks on the GPU backend; the
/// porous terms and the interface rows go through the device as host
/// vectors, the same code on every device. A build without the `cuda`
/// feature refuses at the device, not with POR002; a build with it on a
/// machine with a GPU runs. A matrix with a temperature of its own passes
/// too since GPU plan G9 (its extended system is solved on the host from
/// the device's buffers).
#[test]
fn heat_pipe_is_not_refused_on_the_gpu() {
    let on_gpu = |t: String, name: &str| {
        let t = format!("{t}\n[run]\nbackend = \"cuda\"\n");
        FlowCase::from_toml(&t, &cases()).and_then(|c| {
            run(
                &c,
                name,
                &std::env::temp_dir().join(format!("foehncraft_hp_{name}_{}", std::process::id())),
                |_| {},
            )
        })
    };
    if let Err(e) = on_gpu(text(), "gpu_slab") {
        let code = diag::of_error(&e).code.to_string();
        assert_ne!(code, "POR002", "{e:#}");
        assert!(format!("{e:#}").to_lowercase().contains("cuda"), "{e:#}");
    }
    let store = std::fs::read_to_string(cases().join("porous_storage_charge.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    if let Err(e) = on_gpu(store, "gpu_store") {
        assert_ne!(diag::of_error(&e).code.to_string(), "POR002", "{e:#}");
        assert!(format!("{e:#}").to_lowercase().contains("cuda"), "{e:#}");
    }
}
