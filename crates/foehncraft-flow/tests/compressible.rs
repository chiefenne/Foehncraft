//! Step 33, stages AS1, AS1b and AS2: the all-speed compressible form,
//! ρ(p, T) with the local pressure, the compressible pressure equation and
//! the conservative total energy (`[energy] density = "compressible"`),
//! with PISO, SIMPLEC and the coupled algorithm. Checks V1 (a sound pulse
//! against the solution of d'Alembert, at the isentropic speed of sound),
//! V1b (a closed tube filled through an inlet, the adiabatic law), V6 (the
//! low-Mach limit), V6b (a gas film with a pressure ratio of 2) and the
//! energy checks of stage AS2 (a closed tube keeps its total energy, the
//! work of a moving wall is the heat of the gas) of
//! docs/requirements/step33-all-speed-compressible.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

const P_OP: f64 = 101_325.0;
/// The gas of the cases: R/M of the molar mass of dry air, γ = c_p/(c_p −
/// R/M) with c_p = 1005 J/(kg K).
const R_GAS: f64 = 8.314_462_618 / 0.028_964_7;
const GAMMA: f64 = 1005.0 / (1005.0 - R_GAS);

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_cmp_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn run_case(case: &FlowCase, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// `text` with `from` replaced by `to`; fails when `from` is not there.
fn with(text: &str, from: &str, to: &str) -> String {
    assert!(text.contains(from), "the case has no `{from}`");
    text.replace(from, to)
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

/// V1: a pressure pulse of 100 Pa in a closed tube splits into two pulses
/// of 50 Pa that run apart at the isentropic speed of sound √(γ R T/M);
/// after 0.84 ms the velocity and the pressure are those of d'Alembert's
/// solution to a few 10⁻³, the mass and the total energy are kept to
/// round-off and nothing is warned.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn sound_pulse_runs_at_the_speed_of_sound() {
    let case = parse(&text("sound_pulse_tube.toml"));
    let rep = run_case(&case, "pulse");
    let s = &rep.solves[0];
    let e = s.errors.as_ref().unwrap();
    // measured 1.02e-3, 3.15e-3 and 2.69e-3
    assert!(e.l2 < 1.5e-3, "L2 velocity error {}", e.l2);
    assert!(e.linf < 4.5e-3, "largest velocity error {}", e.linf);
    assert!(e.pressure_linf < 4e-3, "pressure error {}", e.pressure_linf);
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert_eq!(c.operating_pressure, P_OP);
    // each half of the pulse carries 50 Pa
    assert!(
        (c.pressure_max - P_OP - 50.0).abs() < 0.2,
        "largest pressure {}",
        c.pressure_max - P_OP
    );
    assert!(
        (c.pressure_min - P_OP).abs() < 0.05,
        "smallest pressure {}",
        c.pressure_min - P_OP
    );
    // measured 8e-13 of the mass
    assert!(
        (d.mass - d.mass_start).abs() <= 1e-11 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // closed and adiabatic: the total energy stays (measured 2e-14 J of
    // −0.62 J, the sensible enthalpy counted from 298.15 K, with the
    // three outer iterations of the case)
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    assert!(
        (e1 - e0).abs() < 1e-11 * e0.abs(),
        "total energy {e0} to {e1} J"
    );
    // the gas warms where the wave compresses it, 50 Pa along the
    // isentrope are 0.0423 K; the gas of the start pulse (300 K under
    // 100 Pa more) went back to the level along its isentrope and stays
    // in the middle 0.0845 K colder
    let t = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
    let k = (GAMMA - 1.0) / GAMMA;
    let warm = 300.0 * (1.0 + 50.0 / P_OP).powf(k);
    let cold = 300.0 * (P_OP / (P_OP + 100.0)).powf(k);
    assert!(
        (t.max - warm).abs() < 3e-4 && (t.min - cold).abs() < 3e-4,
        "temperature {} to {} K, {cold} to {warm} K expected",
        t.min,
        t.max
    );
    assert!(c.continuity.unwrap().abs() < 1e-6, "{:?}", c.continuity);
    assert!(s.mass_imbalance.abs() < 1e-6, "{}", s.mass_imbalance);
    // a = √(γ R T/M) = 347.201 m/s on cells of 2.5 mm with Δt = 2e-6 s
    let cfl = c.acoustic_courant.unwrap();
    assert!((cfl - 0.2778).abs() < 1e-3, "acoustic Courant number {cfl}");
    // the storage term rules the matrix: every solve with Jacobi
    assert_eq!(c.jacobi_solves, c.pressure_solves);
    assert!(d.mach_max.unwrap() < 1e-3);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    assert!(
        lim.iter().all(|l| l.code != diag::CMP_ACOUSTIC_COURANT),
        "{lim:?}"
    );
}

/// V1: the error of the pulse falls with the second power of the cell size
/// and the time step together (central differences, BDF2). A pulse of 1 Pa,
/// so that the steepening of a finite wave stays below the error.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn sound_pulse_converges_at_second_order() {
    let fine = with(
        &text("sound_pulse_tube.toml"),
        "amplitude = 100.0",
        "amplitude = 1.0",
    );
    let coarse = with(
        &with(
            &with(&fine, "cells = [400, 1, 1]", "cells = [200, 1, 1]"),
            "upper = [1.0, 0.0025, 0.0025]",
            "upper = [1.0, 0.005, 0.005]",
        ),
        "time_step = 2.0e-6",
        "time_step = 4.0e-6",
    );
    let err = |t: &str, name: &str| {
        let rep = run_case(&parse(t), name);
        rep.solves[0].errors.as_ref().unwrap().l2
    };
    let (ec, ef) = (err(&coarse, "pulse_200"), err(&fine, "pulse_400"));
    let order = (ec / ef).log2();
    // measured 5.43e-3 and 1.37e-3: order 1.99
    assert!(
        (1.85..=2.15).contains(&order),
        "order {order} ({ec} to {ef})"
    );
}

/// A time step ten times larger (an acoustic Courant number of 2.8): the
/// run is stable, the pressure solve takes the multigrid, the pulse is
/// damped and the run says so in its limitations (CMP010), not as a
/// warning. Above an acoustic Courant number of one the pressure and the
/// temperature of a step need more outer iterations to meet (eight here;
/// with three the mass account of a step stays open, BAL001).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn large_time_step_is_stable_and_listed() {
    let case = parse(&with(
        &with(
            &text("sound_pulse_tube.toml"),
            "time_step = 2.0e-6",
            "time_step = 2.0e-5",
        ),
        "outer_iterations = 3",
        "outer_iterations = 8",
    ));
    let rep = run_case(&case, "pulse_cfl2");
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    let cfl = c.acoustic_courant.unwrap();
    assert!((cfl - 2.778).abs() < 1e-2, "acoustic Courant number {cfl}");
    assert_eq!(c.jacobi_solves, 0);
    assert_eq!(c.multigrid_fallbacks, 0);
    // damped, not lost: the pulses keep more than 90 % of their 50 Pa
    // (measured 46.98 Pa)
    assert!(
        c.pressure_max - P_OP > 45.0 && c.pressure_max - P_OP < 50.0,
        "largest pressure {}",
        c.pressure_max - P_OP
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    let l = lim
        .iter()
        .find(|l| l.code == diag::CMP_ACOUSTIC_COURANT)
        .expect("CMP010 in the limitations");
    assert_eq!(l.feature.as_deref(), Some("compressible.all_speed"));
    assert!(l.message.contains("2.7"), "{}", l.message);
}

/// Stage AS2: a pulse of 20 kPa (a fifth of the pressure, waves of Mach
/// number 0.06 that steepen) in the closed tube. No heat and no work cross
/// its walls, so the mass and the total energy Σ V (ρ (h_s + ½|u|²) − p)
/// stay to round-off, and the gas in the wave follows its isentrope.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_tube_keeps_its_total_energy() {
    let case = parse(&with(
        &with(
            &text("sound_pulse_tube.toml"),
            "amplitude = 100.0",
            "amplitude = 20000.0",
        ),
        "outer_iterations = 3",
        "outer_iterations = 8",
    ));
    let rep = run_case(&case, "pulse_strong");
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    // measured 4e-15 J of −0.63 J and 1e-13 of the mass
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    assert!(
        (e1 - e0).abs() < 1e-11 * e0.abs(),
        "total energy {e0} to {e1} J"
    );
    assert!(
        (d.mass - d.mass_start).abs() <= 1e-11 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // a wave of finite strength: 9.5 kPa are left of the 10 kPa of each
    // half, at a Mach number of 0.064
    assert!(c.pressure_max - P_OP > 9000.0, "{}", c.pressure_max - P_OP);
    assert!(d.mach_max.unwrap() > 0.05, "{:?}", d.mach_max);
    // the warmest gas is the most compressed one, on the isentrope of the
    // gas at rest: 307.785 K (measured 2e-4 K apart)
    let t = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
    let hot = 300.0 * (c.pressure_max / P_OP).powf((GAMMA - 1.0) / GAMMA);
    assert!(
        (t.max - hot).abs() < 5e-3,
        "largest temperature {} K, {hot} K on the isentrope",
        t.max
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
}

/// V1b: a closed tube filled through an inlet at 1 m/s. The gas stores the
/// inflow and no heat leaves, so the total energy grows by the enthalpy
/// that enters: p/p₀ = exp(γ u t/L) and M/M₀ = 1 + (exp(γ u t/L) − 1)/γ,
/// after 10 ms 1.150254 and 1.107337. The gas of the start is compressed
/// along its isentrope. The mass account of every step closes (BDF1), and
/// the same boundaries without `[time]` are refused (BC014).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_tube_stores_the_inflow() {
    let t = text("compressible_tube_filling.toml");
    let rep = run_case(&parse(&t), "filling");
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    let exact = (GAMMA * 0.1).exp();
    let exact_mass = 1.0 + (exact - 1.0) / GAMMA;
    // measured 1.107349 against 1.107337 (the time error of BDF1)
    assert!(
        (d.mass / d.mass_start - exact_mass).abs() < 3e-5,
        "mass ratio {} against {exact_mass}",
        d.mass / d.mass_start
    );
    // uniform to the 6 Pa of the wave of the start (measured 1.150254 to
    // 1.150257 against 1.150254)
    for p in [c.pressure_min, c.pressure_max] {
        assert!(
            (p / P_OP - exact).abs() < 1e-4,
            "pressure ratio {} against {exact}",
            p / P_OP
        );
    }
    // the gas of the start, at the closed end, went along its isentrope
    // to 312.238 K (measured 312.239 K); the gas that entered last, in the
    // first cell, is at 301.8 K
    let temp = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
    let hot = 300.0 * exact.powf((GAMMA - 1.0) / GAMMA);
    assert!(
        (temp.max - hot).abs() < 0.02 && temp.min > 300.0 && temp.min < 303.0,
        "temperature {} to {} K, {hot} K expected at the closed end",
        temp.min,
        temp.max
    );
    let b = s.balance.as_ref().unwrap();
    assert!(
        b.largest_mass_relative.abs() < 1e-8,
        "step mass imbalance {}",
        b.largest_mass_relative
    );
    assert!(c.continuity.unwrap().abs() < 1e-8, "{:?}", c.continuity);
    // the acoustic Courant number is 1.4: the multigrid takes the solves
    assert_eq!(c.jacobi_solves, 0);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    // no reference cell: the note of the boundary check says so
    assert!(
        rep.findings
            .iter()
            .any(|f| f.code == diag::BC_REFERENCE_CELL && f.message.contains("mass in the domain")),
        "{:?}",
        rep.findings
    );
    // the first law of the open tube: without conduction (which takes
    // 1.4 % of the sensible enthalpy out again through the inlet at 300 K)
    // the total energy grows by exactly what the flow carries in,
    // ΔE = (h_s(300 K) + ½ u²) ΔM (measured 6.5e-11 apart)
    let rep = run_case(
        &parse(&with(&t, "conductivity = 0.0263", "conductivity = 1e-12")),
        "filling_adiabatic",
    );
    let d = rep.solves[0].density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    let carried =
        (1005.0 * (300.0 - foehncraft_flow::energy::H_REF_T) + 0.5) * (d.mass - d.mass_start);
    assert!(
        ((e1 - e0) / carried - 1.0).abs() < 1e-7,
        "the total energy rose by {} J, the flow carried in {carried} J",
        e1 - e0
    );
    // steady: nothing can store the inflow
    let steady = with(
        &with(
            &t,
            "[time]\nscheme = \"bdf1\"\ntime_step = 1.0e-5\nend_time = 1.0e-2\n",
            "",
        ),
        "outer_iterations = 12\nouter_tolerance = 1e-10",
        "max_iterations = 20",
    );
    let (code, msg) = refused(&steady);
    assert!(msg.contains(diag::BC_UNBALANCED), "{code}: {msg}");
}

/// V6: the lid-driven cavity at Re = 100 with a gas at a Mach number of
/// 0.003 and a lid 3 K warmer than the walls. The all-speed form gives the
/// flow of the low-Mach form of stage 7c (the same gas with
/// `density = "variable"` in a closed volume) to 10⁻⁵ of the lid velocity,
/// in about the same number of iterations; the steady closed cavity keeps
/// its mass, and its pressure level is p₀ of the low-Mach form. Both meet
/// the reference values of Ghia et al. (1982) in the band of the
/// incompressible case. Stage AS2: the work of the lid on the gas is the
/// heat source of the total energy over the cavity (kinetic energy that
/// friction or the scheme takes becomes heat); the low-Mach form without
/// `viscous_heating` loses it.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn low_mach_cavity_is_the_low_mach_flow() {
    let t = text("cavity_re100_compressible.toml");
    let all_speed = run_case(&parse(&t), "cavity");
    let low_mach = run_case(
        &parse(&with(
            &t,
            "\ndensity = \"compressible\"\n",
            "\ndensity = \"variable\"\nthermodynamic_pressure = \"closed-volume\"\n",
        )),
        "cavity_low_mach",
    );
    let (a, b) = (&all_speed.solves[0], &low_mach.solves[0]);
    assert!(a.converged && b.converged);
    assert!(all_speed.failures.is_empty(), "{:?}", all_speed.failures);
    let (ra, rb) = (a.reference.as_ref().unwrap(), b.reference.as_ref().unwrap());
    // measured 0.0043 and 0.0096
    assert!(ra.u_max_dev < 0.02 && ra.v_max_dev < 0.02);
    let diff =
        ra.u.iter()
            .zip(&rb.u)
            .chain(ra.v.iter().zip(&rb.v))
            .map(|(x, y)| (x.1 - y.1).abs())
            .fold(0.0, f64::max);
    // measured 4.1e-7 (the Mach number squared is 7.5e-6)
    assert!(diff < 1e-5, "centre-line difference {diff}");
    let n = (a.iterations as f64 / b.iterations as f64 - 1.0).abs();
    // measured 446 and 446
    assert!(n < 0.1, "{} and {} iterations", a.iterations, b.iterations);
    // the work of the lid, 3.507e-3 W, is the heat of the gas (measured
    // 3.0e-6 apart at this tolerance)
    let heat = |s: &foehncraft_flow::case::Solve| {
        let e = s.scalars.iter().find_map(|x| x.energy.as_ref()).unwrap();
        e.source
    };
    let work = |s: &foehncraft_flow::case::Solve| {
        let fl = &s.balance.as_ref().unwrap().first_law;
        fl.iter().find(|f| f.region == "domain").unwrap().e_work
    };
    assert!(
        work(a) > 3e-3 && (heat(a) / work(a) - 1.0).abs() < 1e-4,
        "heat source {} W against the work of the lid {} W",
        heat(a),
        work(a)
    );
    assert!((work(b) / work(a) - 1.0).abs() < 1e-5 && heat(b) == 0.0);
    assert!(all_speed.warnings.is_empty(), "{:?}", all_speed.warnings);
    let d = a.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!(d.mach_max.unwrap() < 0.003);
    // a steady run: no storage term, no acoustic Courant number
    assert!(c.acoustic_courant.is_none() && c.continuity.is_none());
    assert_eq!(c.jacobi_solves, 0);
    assert_eq!(c.multigrid_fallbacks, 0);
    // the closed cavity keeps the mass of its start state (to the
    // tolerance of the outer iterations; measured 8e-8) …
    assert!(
        (d.mass - d.mass_start).abs() < 1e-6 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // … so the pressure level rises with the warmer gas, to p₀ of the
    // low-Mach form (101 618.4 Pa; the cavity holds ±2 Pa around it)
    let low = b.density.as_ref().unwrap();
    assert!(low.closed_volume && low.compressible.is_none());
    let level = 0.5 * (c.pressure_min + c.pressure_max);
    assert!(
        (level - low.p0).abs() < 2.0 && low.p0 > P_OP + 250.0,
        "pressure level {level} against p₀ = {}",
        low.p0
    );
    // the note of the boundary check names the closure
    assert!(
        all_speed
            .findings
            .iter()
            .any(|f| f.code == diag::BC_REFERENCE_CELL && f.message.contains("keeps the mass")),
        "{:?}",
        all_speed.findings
    );
}

/// AS1b: the coupled algorithm with the compressibility terms in its
/// continuity row and in the pressure block of its preconditioner gives
/// the discrete solution of SIMPLEC (the residuals are the same): the
/// lid-driven cavity of V6, both converged to 10⁻¹⁰.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn coupled_algorithm_gives_the_simplec_solution() {
    let t = with(
        &text("cavity_re100_compressible.toml"),
        "tolerance = 1e-8",
        "tolerance = 1e-10",
    );
    let simplec = run_case(&parse(&t), "cavity_tight");
    let coupled = run_case(
        &parse(&with(
            &t,
            "[solver]\n",
            "[solver]\nalgorithm = \"coupled\"\n",
        )),
        "cavity_coupled",
    );
    let (a, b) = (&simplec.solves[0], &coupled.solves[0]);
    assert!(a.converged && b.converged);
    assert!(coupled.failures.is_empty(), "{:?}", coupled.failures);
    assert!(coupled.warnings.is_empty(), "{:?}", coupled.warnings);
    let (ra, rb) = (a.reference.as_ref().unwrap(), b.reference.as_ref().unwrap());
    let diff =
        ra.u.iter()
            .zip(&rb.u)
            .chain(ra.v.iter().zip(&rb.v))
            .map(|(x, y)| (x.1 - y.1).abs())
            .fold(0.0, f64::max);
    // measured 1.0e-8 at this tolerance, 770 and 775 outer iterations
    // (2e-11 with both at 10⁻¹²)
    assert!(diff < 1e-7, "centre-line difference {diff}");
    let (da, db) = (a.density.as_ref().unwrap(), b.density.as_ref().unwrap());
    let (ca, cb) = (
        da.compressible.as_ref().unwrap(),
        db.compressible.as_ref().unwrap(),
    );
    // the closed cavity keeps its mass with both (measured 8e-10 of it),
    // so the pressure level is the same (measured 4e-7 Pa of 101 620 Pa)
    assert!((db.mass - db.mass_start).abs() < 1e-8 * db.mass);
    assert!(
        (ca.pressure_min - cb.pressure_min).abs() < 1e-3
            && (ca.pressure_max - cb.pressure_max).abs() < 1e-3,
        "pressure {} to {} against {} to {}",
        ca.pressure_min,
        ca.pressure_max,
        cb.pressure_min,
        cb.pressure_max
    );
    assert_eq!(cb.multigrid_fallbacks, 0);
}

/// V6b: a gas film, an ideal gas creeping through a gap between walls at
/// 300 K from 2 bar to 1 bar; with the Prandtl number of air it stays at
/// the temperature of the walls to 10⁻³ K (friction heats it at the
/// walls, expansion cools it in the middle, the total energy of stage AS2
/// holds both). The pressure follows the square-root law of
/// the Reynolds equation and the mass flow is
/// h³ (p₁² − p₂²)/(24 μ R T L), on N cells across the gap times 1 + 2/N²
/// (the parabola on a uniform mesh). SIMPLEC and the coupled algorithm
/// give the same flow; the low-Mach form, whose density follows one
/// pressure, gives two thirds of it.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn gas_film_follows_the_square_root_law() {
    let t = text("gas_film_gap.toml");
    let two = with(&t, "levels = [0, 1, 2]", "levels = [0, 1]");
    let coupled = run_case(&parse(&two), "film");
    assert!(coupled.failures.is_empty(), "{:?}", coupled.failures);
    assert!(coupled.warnings.is_empty(), "{:?}", coupled.warnings);
    let flow = |s: &foehncraft_flow::case::Solve| {
        let b = |n: &str| s.boundaries.iter().find(|b| b.name == n).unwrap().mass_flow;
        // in = out to the tolerance of the outer iterations
        assert!((b("xmin") + b("xmax")).abs() < 1e-7 * b("xmax"));
        b("xmax")
    };
    // per metre of depth 1.1612e-3 kg/(s m); the gap is 1 mm deep
    let (r_gas, temp) = (8.314_462_618 / 0.028_964_7, 300.0);
    let exact = 1e-9 * (4e10 - 1e10) / (24.0 * 0.125 * r_gas * temp * 0.1) * 1e-3;
    let (m0, m1) = (flow(&coupled.solves[0]), flow(&coupled.solves[1]));
    for (m, n) in [(m0, 16.0), (m1, 32.0)] {
        let discrete = exact * (1.0 + 2.0 / (n * n));
        // measured 1.1e-5 and 1.0e-6
        assert!(
            (m / discrete - 1.0).abs() < 1e-4,
            "mass flow {m} against {discrete} on {n} cells across"
        );
    }
    // second order: the extrapolated value (measured 2.2e-6; the third
    // mesh of the case file shows the film solution's own error, inertia
    // and the ends, at 2e-5)
    let extrapolated: f64 = (4.0 * m1 - m0) / 3.0;
    assert!(
        (extrapolated / exact - 1.0).abs() < 1e-4,
        "extrapolated mass flow {extrapolated} against {exact}"
    );
    // the error norms of the whole field hold the layer at the outlet
    // (measured 2.7e-3 and 8.1e-4)
    for s in &coupled.solves {
        let e = s.errors.as_ref().unwrap();
        assert!(e.l2 < 5e-3, "L2 velocity error {}", e.l2);
    }
    // one temperature to 10⁻³ K (measured 299.99925 to 300.000002 K), and
    // the heat balance closes: friction and expansion exchange 0.07 W
    // across the gap, 10⁻¹⁰ W stay open
    for s in &coupled.solves {
        let t = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
        assert!(
            t.min > 299.998 && t.max < 300.001,
            "temperature {} to {} K",
            t.min,
            t.max
        );
        let e = t.energy.as_ref().unwrap();
        assert!(e.imbalance.abs() < 1e-7, "heat balance {} W", e.imbalance);
    }
    // the density falls to half along the gap at a small Mach number
    let d = coupled.solves[0].density.as_ref().unwrap();
    assert!(
        (d.rho_max / d.rho_min - 2.0).abs() < 0.02,
        "{} to {}",
        d.rho_min,
        d.rho_max
    );
    assert!(d.mach_max.unwrap() < 0.01);
    // SIMPLEC: the same flow on the first mesh (measured 3e-8 at this
    // tolerance), in 385 outer iterations against 27
    let one = with(&t, "levels = [0, 1, 2]", "levels = [0]");
    let simplec = run_case(
        &parse(&with(
            &one,
            "algorithm = \"coupled\"",
            "algorithm = \"simplec\"",
        )),
        "film_simplec",
    );
    let ms = flow(&simplec.solves[0]);
    assert!((ms / m0 - 1.0).abs() < 1e-5, "SIMPLEC {ms}, coupled {m0}");
    assert!(simplec.solves[0].iterations > 5 * coupled.solves[0].iterations);
    // the low-Mach form: the density of the operating pressure p₂
    // everywhere and a linear pressure, so its mass flow is
    // 2 p₂/(p₁ + p₂) = 2/3 of the one above
    let low = with(
        &with(&one, "density = \"compressible\"", "density = \"variable\""),
        "max_error = 5e-3\n",
        "",
    );
    let low = with(
        &low,
        "[analytic]\ntype = \"gas-film\"\nupper = 1.0e-3             # m, the gap height (the lower wall is y = 0)\nlength = 0.1               # m\ninlet_pressure = 200000.0  # Pa, absolute\noutlet_pressure = 100000.0 # Pa, absolute\n",
        "",
    );
    let low = run_case(&parse(&low), "film_low_mach");
    let ml = flow(&low.solves[0]);
    assert!(
        (ml / m0 - 2.0 / 3.0).abs() < 1e-4,
        "low-Mach mass flow {ml} against two thirds of {m0}"
    );
}

/// The settings the all-speed form does not take (CMP001), a fluid whose
/// density does not follow the pressure (CMP002) and a start state without
/// a positive pressure (CMP003).
#[test]
fn compressible_settings_are_checked() {
    let t = text("sound_pulse_tube.toml");
    let energy = "\ndensity = \"compressible\"\n";
    for (from, to, key) in [
        (
            energy,
            "\ndensity = \"compressible\"\nthermodynamic_pressure = \"closed-volume\"\n",
            "thermodynamic_pressure",
        ),
        (
            energy,
            "\ndensity = \"compressible\"\npressure_work = \"none\"\n",
            "pressure_work",
        ),
        (
            "scheme = \"bdf2\"",
            "scheme = \"crank-nicolson\"",
            "Crank–Nicolson",
        ),
        (
            "[solver]\n",
            "[turbulence]\nmodel = \"k-omega-sst\"\n\n[solver]\n",
            "turbulence model",
        ),
        (
            "[solver]\n",
            "[gravity]\nvector = [0.0, -9.81, 0.0]\n\n[solver]\n",
            "gravity",
        ),
    ] {
        let (code, msg) = refused(&with(&t, from, to));
        assert_eq!(code, diag::CMP_UNSUPPORTED, "{key}: {msg}");
        assert!(msg.contains(key), "{key}: {msg}");
    }
    // a constant density has no pressure to follow
    let (code, msg) = refused(&with(
        &t,
        "density = { form = \"ideal-gas\", source = \"ideal gas, rho = p M / (R T)\" }",
        "density = 1.2",
    ));
    assert_eq!(code, diag::CMP_NO_PRESSURE, "{msg}");
    // a start pulse of −2 bar: the absolute pressure is not positive
    let (code, msg) = refused(&with(&t, "amplitude = 100.0", "amplitude = -2.0e5"));
    assert_eq!(code, diag::CMP_NOT_POSITIVE, "{msg}");
    assert!(msg.contains("absolute pressure"), "{msg}");
}
