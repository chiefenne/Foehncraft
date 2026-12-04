//! Step 33, stage AS1: the all-speed compressible form, ρ(p, T) with the
//! local pressure and the compressible pressure equation
//! (`[energy] density = "compressible"`). Checks V1 (a sound pulse against
//! the solution of d'Alembert), V1b (a closed tube filled through an inlet)
//! and V6 (the low-Mach limit) of docs/requirements/step33-all-speed-compressible.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

const P_OP: f64 = 101_325.0;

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
/// of 50 Pa that run apart at the speed of sound; after 1 ms the velocity
/// and the pressure are those of d'Alembert's solution to a few 10⁻³, the
/// mass is kept to round-off and nothing is warned.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn sound_pulse_runs_at_the_speed_of_sound() {
    let case = parse(&text("sound_pulse_tube.toml"));
    let rep = run_case(&case, "pulse");
    let s = &rep.solves[0];
    let e = s.errors.as_ref().unwrap();
    // measured 8.1e-4, 2.5e-3 and 2.0e-3
    assert!(e.l2 < 1.2e-3, "L2 velocity error {}", e.l2);
    assert!(e.linf < 3.5e-3, "largest velocity error {}", e.linf);
    assert!(e.pressure_linf < 3e-3, "pressure error {}", e.pressure_linf);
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
    assert!(
        (d.mass - d.mass_start).abs() <= 1e-13 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    assert!(c.continuity.unwrap().abs() < 1e-6, "{:?}", c.continuity);
    assert!(s.mass_imbalance.abs() < 1e-6, "{}", s.mass_imbalance);
    // a = √(R T/M) = 293.456 m/s on cells of 2.5 mm with Δt = 2e-6 s
    let cfl = c.acoustic_courant.unwrap();
    assert!((cfl - 0.2348).abs() < 1e-3, "acoustic Courant number {cfl}");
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
    // measured 4.88e-3 and 1.23e-3: order 1.99
    assert!(
        (1.85..=2.15).contains(&order),
        "order {order} ({ec} to {ef})"
    );
}

/// A time step ten times larger (an acoustic Courant number of 2.3): the
/// run is stable, the pressure solve takes the multigrid, the pulse is
/// damped and the run says so in its limitations (CMP010), not as a
/// warning.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn large_time_step_is_stable_and_listed() {
    let case = parse(&with(
        &text("sound_pulse_tube.toml"),
        "time_step = 2.0e-6",
        "time_step = 2.0e-5",
    ));
    let rep = run_case(&case, "pulse_cfl2");
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    let cfl = c.acoustic_courant.unwrap();
    assert!((cfl - 2.348).abs() < 1e-2, "acoustic Courant number {cfl}");
    assert_eq!(c.jacobi_solves, 0);
    assert_eq!(c.multigrid_fallbacks, 0);
    // damped, not lost: the pulses keep more than 90 % of their 50 Pa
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
    assert!(l.message.contains("2.34"), "{}", l.message);
}

/// V1b: a closed tube filled through an inlet at 1 m/s. The gas stores the
/// inflow: M/M₀ = p/p₀ = exp(u t/L) at the constant temperature, 10 ms
/// give e^0.1. The mass account of every step closes (BDF1), and the same
/// boundaries without `[time]` are refused (BC014).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_tube_stores_the_inflow() {
    let t = text("compressible_tube_filling.toml");
    let rep = run_case(&parse(&t), "filling");
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    let exact = 0.1f64.exp();
    // measured 1.105180 against 1.105171 (the time error of BDF1)
    assert!(
        (d.mass / d.mass_start - exact).abs() < 3e-5,
        "mass ratio {} against {exact}",
        d.mass / d.mass_start
    );
    // uniform to the 6 Pa of the wave of the start
    for p in [c.pressure_min, c.pressure_max] {
        assert!(
            (p / P_OP - exact).abs() < 1e-4,
            "pressure ratio {} against {exact}",
            p / P_OP
        );
    }
    let b = s.balance.as_ref().unwrap();
    assert!(
        b.largest_mass_relative.abs() < 1e-8,
        "step mass imbalance {}",
        b.largest_mass_relative
    );
    assert!(c.continuity.unwrap().abs() < 1e-8, "{:?}", c.continuity);
    // the acoustic Courant number is 1.18: the multigrid takes the solves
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
    // steady: nothing can store the inflow
    let steady = with(
        &with(
            &t,
            "[time]\nscheme = \"bdf1\"\ntime_step = 1.0e-5\nend_time = 1.0e-2\n",
            "",
        ),
        "outer_iterations = 3\nouter_tolerance = 1e-10",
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
/// incompressible case.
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
    // measured 4.5e-7 (the Mach number squared is 7.5e-6)
    assert!(diff < 1e-5, "centre-line difference {diff}");
    let n = (a.iterations as f64 / b.iterations as f64 - 1.0).abs();
    assert!(n < 0.1, "{} and {} iterations", a.iterations, b.iterations);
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
            "[solver]\n",
            "[solver]\nalgorithm = \"coupled\"\n",
            "coupled algorithm",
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
