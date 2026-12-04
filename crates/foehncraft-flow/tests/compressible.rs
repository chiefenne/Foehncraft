//! Step 33, stages AS1 to AS3: the all-speed compressible form, ρ(p, T)
//! with the local pressure, the compressible pressure equation and the
//! conservative total energy (`[energy] density = "compressible"`), with
//! PISO, SIMPLEC and the coupled algorithm. Checks V1 (a sound pulse
//! against the solution of d'Alembert, at the isentropic speed of sound),
//! V1b (a closed tube filled through an inlet, the adiabatic law), V6 (the
//! low-Mach limit), V6b (a gas film with a pressure ratio of 2), the
//! energy checks of stage AS2 (a closed tube keeps its total energy, the
//! work of a moving wall is the heat of the gas) and, of stage AS3, V3 (a
//! converging-diverging nozzle against the exact quasi-one-dimensional
//! flow: the choked mass flow, the normal shock against the back pressure,
//! the supersonic outlet) with the boundary conditions (total pressure and
//! total temperature, mass flow, non-reflecting outlets) and, of stage
//! AS3b, the shock flux of the hybrid form: V2 (shock tubes against the
//! exact solution of the Riemann problem), V3 without the ringing behind
//! the shock, the plane nozzle, and the low-Mach limit unchanged, of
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

/// A run whose output folder stays (for its line output); the caller
/// removes it.
fn run_keep(case: &FlowCase, name: &str) -> (FlowReport, PathBuf) {
    let dir = out(name);
    let rep = run(case, name, &dir, |_| {}).unwrap();
    (rep, dir)
}

/// The points of a line output `line_<name>.csv`: x, u, v, the pressure
/// relative to the operating pressure and the temperature.
struct LinePoint {
    x: f64,
    u: f64,
    v: f64,
    p: f64,
    t: f64,
}

fn line(dir: &Path, name: &str) -> Vec<LinePoint> {
    let text = std::fs::read_to_string(dir.join(format!("line_{name}.csv"))).unwrap();
    let mut rows = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split(',').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (x, u, v, p, t) = (col("x"), col("u"), col("v"), col("p"), col("temperature"));
    rows.map(|r| {
        let f: Vec<f64> = r.split(',').map(|s| s.parse().unwrap()).collect();
        LinePoint {
            x: f[x],
            u: f[u],
            v: f[v],
            p: f[p],
            t: f[t],
        }
    })
    .collect()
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

/// The exact quasi-one-dimensional flow of an ideal gas through the nozzle
/// of the cases, A/A* = 1 + 2.2 (x/l − 1.5)² for 0 ≤ x ≤ 3 l (Anderson 1995,
/// Computational Fluid Dynamics, chapter 7): the area-Mach relation, the
/// isentropic ratios and the normal shock.
mod nozzle {
    /// A/A* of the Mach number.
    pub fn area_ratio(m: f64, g: f64) -> f64 {
        ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * m * m)).powf((g + 1.0) / (2.0 * (g - 1.0)))
            / m
    }

    /// The Mach number of A/A* on the subsonic or the supersonic branch.
    pub fn mach_of_area(a: f64, g: f64, supersonic: bool) -> f64 {
        let (mut lo, mut hi) = if supersonic { (1.0, 50.0) } else { (1e-9, 1.0) };
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (area_ratio(mid, g) > a) == supersonic {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// p/p₀ of the Mach number.
    pub fn p_ratio(m: f64, g: f64) -> f64 {
        (1.0 + 0.5 * (g - 1.0) * m * m).powf(-g / (g - 1.0))
    }

    /// The total pressure behind a normal shock over the one in front.
    pub fn shock_p0(m1: f64, g: f64) -> f64 {
        (((g + 1.0) * m1 * m1 / 2.0) / (1.0 + 0.5 * (g - 1.0) * m1 * m1)).powf(g / (g - 1.0))
            * ((g + 1.0) / (2.0 * g * m1 * m1 - (g - 1.0))).powf(1.0 / (g - 1.0))
    }

    /// The Mach number behind a normal shock.
    pub fn shock_m2(m1: f64, g: f64) -> f64 {
        ((1.0 + 0.5 * (g - 1.0) * m1 * m1) / (g * m1 * m1 - 0.5 * (g - 1.0))).sqrt()
    }

    /// A/A* of the nozzle at x (in units of l).
    pub fn area(x: f64) -> f64 {
        1.0 + 2.2 * (x - 1.5) * (x - 1.5)
    }

    /// The flow with a normal shock for a back pressure.
    pub struct Shock {
        /// Where the shock stands (in units of l).
        pub x: f64,
        /// The Mach number in front of it.
        pub m1: f64,
        /// The total pressure behind it over the one of the inlet.
        pub p02: f64,
    }

    /// The shock for the back pressure `pe` (over the total pressure of the
    /// inlet) at the outlet x = 3 l.
    pub fn shock(pe: f64, g: f64) -> Shock {
        // (A_e/A*₂)(p_e/p₀₂) = p_e A_e/(p₀₁ A*₁) gives the Mach number of
        // the outlet (the left side falls with it on the subsonic branch)
        let target = pe * area(3.0);
        let (mut lo, mut hi) = (1e-6, 1.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if area_ratio(mid, g) * p_ratio(mid, g) > target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let p02 = pe / p_ratio(0.5 * (lo + hi), g);
        let (mut lo, mut hi) = (1.0, 20.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if shock_p0(mid, g) > p02 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let m1 = 0.5 * (lo + hi);
        Shock {
            x: 1.5 + ((area_ratio(m1, g) - 1.0) / 2.2).sqrt(),
            m1,
            p02,
        }
    }

    /// The Mach number and p/p₀₁ at x (in units of l).
    pub fn state(x: f64, s: &Shock, g: f64) -> (f64, f64) {
        if x < s.x {
            let m = mach_of_area(area(x), g, x > 1.5);
            (m, p_ratio(m, g))
        } else {
            // A*₂ = A*₁ p₀₁/p₀₂
            let m = mach_of_area(area(x) * s.p02, g, false);
            (m, s.p02 * p_ratio(m, g))
        }
    }

    /// The choked mass flow through the throat area (kg/s).
    pub fn mass_flow(p0: f64, t0: f64, throat: f64, g: f64, r: f64) -> f64 {
        p0 * throat * (g / (r * t0)).sqrt() * (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0)))
    }
}

/// The length unit l of the nozzle (m), its total state and the choked
/// mass flow of the one-row case (half a throat of 1 mm, 10 mm deep).
const NOZZLE_L: f64 = 0.1;
const NOZZLE_T0: f64 = 300.0;

fn nozzle_mass_flow() -> f64 {
    nozzle::mass_flow(P_OP, NOZZLE_T0, 0.5 * 0.001 * 0.01, GAMMA, R_GAS)
}

/// The mass flow through a boundary of a solve (kg/s, out of the domain).
fn mass_flow(s: &foehncraft_flow::case::Solve, name: &str) -> f64 {
    s.boundaries
        .iter()
        .find(|b| b.name == name)
        .unwrap()
        .mass_flow
}

/// Where the pressure of the line crosses the mean of the exact pressures
/// in front of and behind the shock (in units of l).
fn shock_position(pts: &[LinePoint], s: &nozzle::Shock) -> f64 {
    let p1 = nozzle::p_ratio(s.m1, GAMMA);
    let p2 = s.p02 * nozzle::p_ratio(nozzle::shock_m2(s.m1, GAMMA), GAMMA);
    let mid = 0.5 * (p1 + p2);
    let p = |q: &LinePoint| (q.p + P_OP) / P_OP;
    pts.windows(2)
        .find(|w| w[0].x > 1.5 * NOZZLE_L && p(&w[0]) < mid && mid <= p(&w[1]))
        .map(|w| (w[0].x + (mid - p(&w[0])) / (p(&w[1]) - p(&w[0])) * (w[1].x - w[0].x)) / NOZZLE_L)
        .expect("a shock in the diverging part")
}

/// V3: the converging-diverging nozzle of the textbooks on one row of 120
/// cells, air from rest at 101 325 Pa and 300 K (a total-pressure inlet
/// with its total temperature) against a back pressure of 0.6784 p₀. The
/// flow is choked: the mass flow is the exact one to 10⁻⁴. A normal shock
/// stands in the diverging part within half a cell of the exact place; in
/// front of it the pressure follows the isentropic flow, behind it the
/// flow with the total pressure the shock left (31 % lost). The total
/// enthalpy is that of the inlet everywhere. The cells next to the shock
/// ring (the hybrid flux of stage AS3b is for that), so the profiles are
/// compared four cells in front of it and twelve behind. The run lists
/// the faces whose density the limiter held back (CMP004).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn nozzle_shock_stands_where_the_exact_flow_has_it() {
    let t = text("nozzle_shock.toml");
    let case = parse(&t);
    let (rep, dir) = run_keep(&case, "nozzle");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    let s = &rep.solves[0];
    // measured 391 outer iterations
    assert!(s.converged && s.iterations < 800, "{}", s.iterations);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    // the choked mass flow, 1.182076 g/s (measured −3.1e-5 of it), in = out
    let exact = nozzle_mass_flow();
    assert!((exact - 1.182_076e-3).abs() < 1e-9, "{exact}");
    let (m_in, m_out) = (mass_flow(s, "inlet"), mass_flow(s, "outlet"));
    assert!(
        (m_out / exact - 1.0).abs() < 1e-4,
        "mass flow {m_out} against the choked {exact} kg/s"
    );
    assert!(
        (m_in + m_out).abs() < 1e-7 * exact,
        "{m_in} in, {m_out} out"
    );
    // the shock: exact at 2.0993 l with a Mach number of 2.0699 in front
    // (measured at 2.1066 l, a third of the cell of 0.025 l)
    let sh = nozzle::shock(0.6784, GAMMA);
    assert!((sh.x - 2.0993).abs() < 1e-4 && (sh.m1 - 2.0699).abs() < 1e-4);
    assert!((sh.p02 - 0.68817).abs() < 1e-5, "{}", sh.p02);
    let xs = shock_position(&pts, &sh);
    assert!(
        (xs - sh.x).abs() < 0.0125,
        "shock at {xs} l, exact at {} l",
        sh.x
    );
    // the pressure in front of the shock (measured 1.2e-3) and behind it
    // (measured 1.7e-4), and the total enthalpy c_p T + ½|u|² against
    // c_p T₀ outside the cells that ring (measured 1.9e-4)
    let (mut front, mut behind, mut enthalpy) = (0.0_f64, 0.0_f64, 0.0_f64);
    for q in &pts {
        let x = q.x / NOZZLE_L;
        if x > sh.x - 0.1 && x < sh.x + 0.3 {
            continue;
        }
        let e = ((q.p + P_OP) / P_OP / nozzle::state(x, &sh, GAMMA).1 - 1.0).abs();
        if x < sh.x {
            front = front.max(e);
        } else {
            behind = behind.max(e);
        }
        let h0 = 1005.0 * q.t + 0.5 * (q.u * q.u + q.v * q.v);
        enthalpy = enthalpy.max((h0 / (1005.0 * NOZZLE_T0) - 1.0).abs());
    }
    assert!(front < 2.5e-3, "pressure in front of the shock {front}");
    assert!(behind < 6e-4, "pressure behind the shock {behind}");
    assert!(enthalpy < 4e-4, "total enthalpy {enthalpy}");
    // the total pressure of the last cell is the one the shock left
    // (measured 0.68792 against 0.68817)
    let q = pts.last().unwrap();
    let mach = q.u / (GAMMA * R_GAS * q.t).sqrt();
    let p0 = (q.p + P_OP) / P_OP / nozzle::p_ratio(mach, GAMMA);
    assert!(
        (p0 / sh.p02 - 1.0).abs() < 1.5e-3,
        "total pressure at the outlet {p0}, exact {}",
        sh.p02
    );
    // the largest Mach number of the cells is the one in front of the
    // shock (measured 2.018; the cell centre lies in front of the shock)
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    let m = d.mach_max.unwrap();
    assert!(m > 1.95 && m < sh.m1, "largest Mach number {m}");
    // the supersonic faces take the upwind-biased density (27 of the 119
    // interior faces: those between the throat and the shock); the limiter
    // acts at the shock only and the run says so
    assert_eq!(c.interior_faces, 119);
    assert!(
        (22..=32).contains(&c.upwind_faces),
        "{} faces",
        c.upwind_faces
    );
    assert!(
        (1..=3).contains(&c.limited_faces),
        "{} faces",
        c.limited_faces
    );
    assert!(c.supersonic_outflow.is_empty() && c.reflecting.is_empty());
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    let l = lim
        .iter()
        .find(|l| l.code == diag::CMP_LIMITED)
        .expect("CMP004 in the limitations");
    assert_eq!(l.feature.as_deref(), Some("compressible.boundaries"));
    assert!(l.message.contains("venkatakrishnan"), "{}", l.message);
    assert!(
        lim.iter().all(|l| l.code != diag::CMP_SUPERSONIC),
        "{lim:?}"
    );
}

/// V3: the shock against the back pressure. A lower back pressure moves
/// the shock down the diverging part and makes it stronger, a higher one
/// moves it to the throat; the mass flow does not notice (the throat is
/// sonic). Back pressures of 0.5 and 0.85 p₀: the exact shocks stand at
/// 2.3398 l (Mach 2.46) and 1.8890 l (Mach 1.70).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn nozzle_shock_follows_the_back_pressure() {
    let t = text("nozzle_shock.toml");
    let exact = nozzle_mass_flow();
    let mut flows = Vec::new();
    for (pe, name) in [(0.5, "nozzle_50"), (0.85, "nozzle_85")] {
        let case = parse(&with(
            &t,
            "pressure = 68738.88",
            &format!("pressure = {}", pe * P_OP),
        ));
        let (rep, dir) = run_keep(&case, name);
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        let s = &rep.solves[0];
        // measured 409 and 472 outer iterations
        assert!(s.converged, "back pressure {pe}");
        assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
        let sh = nozzle::shock(pe, GAMMA);
        let xs = shock_position(&pts, &sh);
        // measured +0.0087 l and +0.0080 l
        assert!(
            (xs - sh.x).abs() < 0.0125,
            "back pressure {pe}: shock at {xs} l, exact at {} l",
            sh.x
        );
        // the pressure of the last cell is the back pressure (measured
        // 1.1e-3 and 4e-4 below it: the cell centre lies half a cell in
        // front of the outlet)
        let q = pts.last().unwrap();
        assert!(((q.p + P_OP) / (pe * P_OP) - 1.0).abs() < 3e-3);
        // measured −3.0e-5 and −3.4e-5
        let m = mass_flow(s, "outlet");
        assert!(
            (m / exact - 1.0).abs() < 1e-4,
            "back pressure {pe}: mass flow {m} against {exact} kg/s"
        );
        flows.push(m);
    }
    // choked: the same mass flow for both (measured 3.5e-6 apart)
    assert!(
        (flows[0] / flows[1] - 1.0).abs() < 2e-5,
        "{} and {} kg/s",
        flows[0],
        flows[1]
    );
    let (lo, hi) = (nozzle::shock(0.5, GAMMA), nozzle::shock(0.85, GAMMA));
    assert!((lo.x - 2.3398).abs() < 1e-4 && (hi.x - 1.8890).abs() < 1e-4);
}

/// A back pressure below the one a shock at the outlet needs (0.21 p₀):
/// the flow leaves supersonic, the pressure of the outlet faces comes
/// from the cells and the given back pressure is not imposed. The run
/// says so (CMP006). Back pressures of 0.1 and 0.15 p₀ give the same flow;
/// the last cell (x = 2.9875 l) is at a Mach number of 3.344 and 0.01640
/// of the total pressure in the exact flow.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn supersonic_outlet_does_not_take_the_back_pressure() {
    let t = text("nozzle_shock.toml");
    let mut last = Vec::new();
    for (pe, name) in [(0.1, "nozzle_10"), (0.15, "nozzle_15")] {
        let case = parse(&with(
            &t,
            "pressure = 68738.88",
            &format!("pressure = {}", pe * P_OP),
        ));
        let (rep, dir) = run_keep(&case, name);
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        let s = &rep.solves[0];
        // measured 201 and 283 outer iterations
        assert!(s.converged, "back pressure {pe}");
        assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
        let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
        assert_eq!(c.supersonic_outflow.len(), 1, "{:?}", c.supersonic_outflow);
        let b = &c.supersonic_outflow[0];
        assert!(b.boundary == "outlet" && b.faces == 1 && b.of == 1, "{b:?}");
        let lim = foehncraft_flow::limitations::of_run(&case, &rep);
        let l = lim
            .iter()
            .find(|l| l.code == diag::CMP_SUPERSONIC)
            .expect("CMP006 in the limitations");
        assert!(l.message.contains("`outlet`"), "{}", l.message);
        // no shock: nothing for the limiter to hold back
        assert_eq!(c.limited_faces, 0);
        let m = mass_flow(s, "outlet");
        assert!((m / nozzle_mass_flow() - 1.0).abs() < 1e-4, "{m}");
        let q = pts.last().unwrap();
        let x = q.x / NOZZLE_L;
        let mach = q.u / (GAMMA * R_GAS * q.t).sqrt();
        let exact = nozzle::mach_of_area(nozzle::area(x), GAMMA, true);
        // measured 3.3587 against 3.3438 and 0.016404 against 0.016398
        assert!(
            (exact - 3.3438).abs() < 1e-4 && (mach / exact - 1.0).abs() < 0.01,
            "Mach number of the last cell {mach}, exact {exact}"
        );
        let p = (q.p + P_OP) / P_OP;
        assert!(
            (p / nozzle::p_ratio(exact, GAMMA) - 1.0).abs() < 2e-3,
            "pressure of the last cell {p} p0"
        );
        // the whole supersonic part follows the isentropic flow (measured
        // 1.6e-3 in the pressure)
        for q in &pts {
            let x = q.x / NOZZLE_L;
            let m = nozzle::mach_of_area(nozzle::area(x), GAMMA, x > 1.5);
            let e = (q.p + P_OP) / P_OP / nozzle::p_ratio(m, GAMMA) - 1.0;
            assert!(e.abs() < 4e-3, "pressure at {x} l: {e}");
        }
        last.push((mach, p));
    }
    // measured 4e-8 apart
    assert!(
        (last[0].0 / last[1].0 - 1.0).abs() < 1e-5 && (last[0].1 / last[1].1 - 1.0).abs() < 1e-5,
        "{last:?}"
    );
}

/// The coupled algorithm on the nozzle: the same shock and the same mass
/// flow as SIMPLEC, in a quarter of the outer iterations (measured 99
/// against 391).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn coupled_algorithm_finds_the_same_shock() {
    let t = text("nozzle_shock.toml");
    let sh = nozzle::shock(0.6784, GAMMA);
    let mut found = Vec::new();
    for (algorithm, name) in [("simplec", "nozzle_s"), ("coupled", "nozzle_c")] {
        let case = parse(&with(
            &t,
            "[solver]\n",
            &format!("[solver]\nalgorithm = \"{algorithm}\"\n"),
        ));
        let (rep, dir) = run_keep(&case, name);
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        let s = &rep.solves[0];
        assert!(s.converged, "{algorithm}");
        assert!(rep.warnings.is_empty(), "{algorithm}: {:?}", rep.warnings);
        found.push((
            shock_position(&pts, &sh),
            mass_flow(s, "outlet"),
            s.iterations,
        ));
    }
    let (a, b) = (found[0], found[1]);
    // measured: the shock 2e-7 l apart, the mass flow 1e-9
    assert!((a.0 - b.0).abs() < 1e-4, "shock at {} and {} l", a.0, b.0);
    assert!((a.1 / b.1 - 1.0).abs() < 1e-6, "{} and {} kg/s", a.1, b.1);
    assert!(2 * b.2 < a.2, "{} and {} outer iterations", a.2, b.2);
}

/// A mass-flow inlet of the all-speed form holds the mass flux of its
/// faces and takes the density of the local pressure. The closed tube
/// filled with 7.3537 mg/s: the mass grows by ṁ t exactly, and with the
/// enthalpy that enters the pressure rises linearly,
/// p = p₀ + γ (R/M) T ṁ t/V (a velocity inlet gives the exponential law of
/// `closed_tube_stores_the_inflow`).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn mass_flow_inlet_holds_the_mass_flow() {
    let case = parse(&text("compressible_tube_mass_inflow.toml"));
    let rep = run_case(&case, "mass_inflow");
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    let (rate, time, volume) = (7.3537e-6, 1.0e-2, 0.1 * 0.0025 * 0.0025);
    // the mass flow of the inlet at the end of the run, to round-off
    let m = mass_flow(s, "xmin");
    assert!((m / -rate - 1.0).abs() < 1e-12, "mass flow {m} kg/s");
    // the mass gain is ṁ t (measured 1e-10 apart)
    let gain = d.mass - d.mass_start;
    assert!(
        (gain / (rate * time) - 1.0).abs() < 1e-8,
        "mass gain {gain} kg against {}",
        rate * time
    );
    // 115 508.6 Pa (measured 115 506.7 to 115 507.5 Pa: the wave of the
    // start and 1.3e-5 below, the heat the inlet face at 300 K takes out
    // of the first cell)
    let exact = P_OP + GAMMA * R_GAS * 300.0 * rate * time / volume;
    assert!((exact - 115_508.6).abs() < 0.1, "{exact}");
    for p in [c.pressure_min, c.pressure_max] {
        assert!(
            (p / exact - 1.0).abs() < 5e-5,
            "pressure {p} against {exact} Pa"
        );
    }
    // the gas of the start, at the closed end, went along its isentrope
    // to 311.44 K
    let temp = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
    let hot = 300.0 * (exact / P_OP).powf((GAMMA - 1.0) / GAMMA);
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
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
}

/// Non-reflecting outlets: the two halves of the sound pulse leave the
/// open tube, 2.4 % come back (the largest velocity left over the one of
/// the pulse, against the solution of d'Alembert for an endless tube).
/// With the pressure fixed at the ends each half comes back whole with
/// the opposite sign, and the run lists the reflecting boundaries
/// (CMP007).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn non_reflecting_outlet_lets_the_pulse_leave() {
    let t = text("sound_pulse_open_tube.toml");
    let case = parse(&t);
    let rep = run_case(&case, "open_tube");
    let s = &rep.solves[0];
    let e = s.errors.as_ref().unwrap();
    // measured 0.011 and 0.024
    assert!(e.l2 < 0.02 && e.linf < 0.04, "{} and {}", e.l2, e.linf);
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    // measured −0.69 and +1.22 Pa left of the 50 Pa of each half
    assert!(
        c.pressure_min - P_OP > -1.5 && c.pressure_max - P_OP < 2.5,
        "pressure {} to {} Pa",
        c.pressure_min - P_OP,
        c.pressure_max - P_OP
    );
    assert!(c.reflecting.is_empty(), "{:?}", c.reflecting);
    // the mass account of every step closes with the waves passing the
    // boundaries (BDF2; measured 2e-9)
    let b = s.balance.as_ref().unwrap();
    assert!(
        b.largest_mass_relative.abs() < 1e-8,
        "step mass imbalance {}",
        b.largest_mass_relative
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    assert!(
        lim.iter().all(|l| l.code != diag::CMP_REFLECTING),
        "{lim:?}"
    );
    // a shorter relaxation length holds the pressure closer and reflects
    // more (0.1 m: measured 0.106 of the pulse; 0.3 m: 0.039)
    let short = parse(&t.replace(
        "\nnon_reflecting = true\n",
        "\nnon_reflecting = true\nrelaxation_length = 0.1\n",
    ));
    let rep = run_case(&short, "open_tube_short");
    let es = rep.solves[0].errors.as_ref().unwrap();
    assert!(es.linf > 2.0 * e.linf && es.linf < 0.5, "{}", es.linf);
    // fixed pressures: the pulses come back with the opposite sign
    // (measured −49.9 Pa)
    let fixed = parse(&t.replace("\nnon_reflecting = true\n", "\n"));
    let rep = run_case(&fixed, "open_tube_fixed");
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    assert!(
        c.pressure_min - P_OP < -45.0 && c.pressure_max - P_OP < 1.0,
        "pressure {} to {} Pa",
        c.pressure_min - P_OP,
        c.pressure_max - P_OP
    );
    assert_eq!(c.reflecting, ["xmin", "xmax"]);
    let lim = foehncraft_flow::limitations::of_run(&fixed, &rep);
    let l = lim
        .iter()
        .find(|l| l.code == diag::CMP_REFLECTING)
        .expect("CMP007 in the limitations");
    assert_eq!(l.feature.as_deref(), Some("compressible.boundaries"));
    assert!(
        l.message.contains("`xmin`") && l.message.contains("non_reflecting"),
        "{}",
        l.message
    );
}

/// `time.max_acoustic_cfl` bounds the adaptive time step by the Courant
/// number of the sound speed: the pulse tube (2.5 mm cells, 347.2 m/s)
/// with a limit of 0.5 takes steps up to 3.6e-6 s. Without it the step
/// follows the flow velocity alone and grows over the waves.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn adaptive_step_keeps_the_acoustic_courant_number() {
    let t = with(
        &text("sound_pulse_tube.toml"),
        "time_step = 2.0e-6\n",
        "time_step = 2.0e-6\nadaptive = true\nmax_acoustic_cfl = 0.5\n",
    );
    let rep = run_case(&parse(&t), "pulse_adaptive");
    let s = &rep.solves[0];
    let tr = s.transient.as_ref().unwrap();
    let sound = (GAMMA * R_GAS * 300.0).sqrt();
    let courant = sound * tr.dt_max / 0.0025;
    // measured 0.5000 (the velocity of the gas adds 3e-4)
    assert!(
        courant > 0.49 && courant <= 0.5,
        "largest step {} s: acoustic Courant number {courant}",
        tr.dt_max
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    // the waves stay resolved (measured an L2 error of 2.1e-3)
    assert!(s.errors.as_ref().unwrap().l2 < 4e-3);
}

/// The Mach number of a total-pressure inlet from its mass flux: the
/// inverse of g = p₀ √(γ/(R T₀)) M (1 + ½(γ − 1) M²)^(−(γ+1)/(2(γ−1))) on
/// the subsonic branch, Mach 1 and "choked" at and above the largest flux
/// the total state can push through, zero without inflow.
#[test]
fn inflow_mach_inverts_the_mass_flux() {
    use foehncraft_flow::compressible::inflow_mach;
    let (p0, t0) = (P_OP, 300.0);
    let flux = |m: f64| {
        p0 * (GAMMA / (R_GAS * t0)).sqrt()
            * m
            * (1.0 + 0.5 * (GAMMA - 1.0) * m * m).powf(-(GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))
    };
    for m in [1e-6, 0.01, 0.0993, 0.3, 0.7, 0.9, 0.99, 0.999] {
        let (found, choked) = inflow_mach(flux(m), p0, t0, GAMMA, R_GAS);
        assert!(!choked, "Mach {m}");
        assert!((found / m - 1.0).abs() < 1e-9, "Mach {m}: {found}");
    }
    // the largest flux: ρ* a* of the total state, 236.4 kg/(m² s) here
    // (the choked mass flow of the nozzle over its throat area)
    let top = flux(1.0);
    assert!((top - nozzle_mass_flow() / (0.5 * 0.001 * 0.01)).abs() < 1e-9 * top);
    for g in [top, 1.5 * top, f64::INFINITY] {
        assert_eq!(inflow_mach(g, p0, t0, GAMMA, R_GAS), (1.0, true));
    }
    for g in [0.0, -10.0, f64::NAN] {
        assert_eq!(inflow_mach(g, p0, t0, GAMMA, R_GAS), (0.0, false));
    }
}

/// The settings the all-speed form does not take (CMP001), a fluid whose
/// density does not follow the pressure (CMP002), a start state without
/// a positive pressure (CMP003), a total-pressure inlet without its total
/// temperature (CMP005) and the keys of stage AS3 where they do not
/// belong.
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
        // (a restart file holds the levels of the low-Mach form only)
        (
            "[solver]\n",
            "[run]\nrestart = \"restart.h5\"\n\n[solver]\n",
            "restart",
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
    // stage AS3: a total-pressure inlet needs its total temperature …
    let n = text("nozzle_shock.toml");
    let (code, msg) = refused(&with(&n, "total_temperature = 300.0\n", ""));
    assert_eq!(code, diag::CMP_TOTAL_TEMPERATURE, "{msg}");
    assert!(msg.contains("total_temperature"), "{msg}");
    // … and takes no static temperature beside it
    let (code, msg) = refused(&with(
        &n,
        "total_temperature = 300.0\n",
        "total_temperature = 300.0\n[boundary.inlet.energy]\ntemperature = 300.0\n",
    ));
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(msg.contains("total_temperature"), "{msg}");
    // a non-reflecting boundary relaxes in time: not in a steady run
    let (code, msg) = refused(&with(
        &n,
        "pressure = 68738.88\n",
        "pressure = 68738.88\nnon_reflecting = true\n",
    ));
    assert_eq!(code, diag::CMP_UNSUPPORTED, "{msg}");
    assert!(msg.contains("non_reflecting"), "{msg}");
    // a relaxation length without `non_reflecting`, and one that is not a
    // length
    let o = text("sound_pulse_open_tube.toml");
    let (code, msg) = refused(&o.replacen(
        "\nnon_reflecting = true\n",
        "\nrelaxation_length = 0.5\n",
        1,
    ));
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(msg.contains("relaxation_length"), "{msg}");
    let (code, msg) = refused(&o.replacen(
        "\nnon_reflecting = true\n",
        "\nnon_reflecting = true\nrelaxation_length = -1.0\n",
        1,
    ));
    assert_eq!(code, diag::CASE_RANGE, "{msg}");
    // the acoustic Courant limit belongs to the adaptive step
    let (code, msg) = refused(&with(
        &t,
        "time_step = 2.0e-6\n",
        "time_step = 2.0e-6\nmax_acoustic_cfl = 0.5\n",
    ));
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(msg.contains("adaptive"), "{msg}");
    // the keys of the all-speed form without it: the low-Mach form of the
    // same cases says which key it does not read
    let low = |x: &str| with(x, "density = \"compressible\"", "density = \"variable\"");
    for (case, key) in [
        (
            // with the static temperature the low-Mach form asks for
            low(&with(
                &n,
                "total_temperature = 300.0\n",
                "total_temperature = 300.0\n[boundary.inlet.energy]\ntemperature = 300.0\n",
            )),
            "total_temperature",
        ),
        (low(&o), "non_reflecting"),
        (
            low(&with(
                &t,
                "[solver]\n",
                "[compressible]\nlimiter = \"none\"\n\n[solver]\n",
            )),
            "[compressible]",
        ),
        (
            low(&with(
                &t,
                "time_step = 2.0e-6\n",
                "time_step = 2.0e-6\nadaptive = true\nmax_acoustic_cfl = 0.5\n",
            )),
            "max_acoustic_cfl",
        ),
    ] {
        let (code, msg) = refused(&case);
        assert_eq!(code, diag::CASE_INCONSISTENT, "{key}: {msg}");
        assert!(msg.contains(key), "{key}: {msg}");
    }
    // a limiter name that does not exist
    let (code, msg) = refused(&with(
        &t,
        "[solver]\n",
        "[compressible]\nlimiter = \"minmod\"\n\n[solver]\n",
    ));
    assert!(
        msg.contains("limiter") || msg.contains("minmod"),
        "{code}: {msg}"
    );
}

/// The exact solution of the Riemann problem against the five tests of
/// Toro (2009, tables 4.1 to 4.3; γ = 1.4): the pressure and the velocity
/// between the waves to the printed digits, the two densities next to the
/// contact surface of the first test, the start state, and a pair of
/// states that leaves a vacuum.
#[test]
fn riemann_solution_is_that_of_the_textbook() {
    use foehncraft_flow::analytic::{Analytic, GasState, riemann};
    let tube = |l: [f64; 3], r: [f64; 3]| Analytic::ShockTube {
        position: 0.0,
        left_pressure: l[2],
        left_temperature: l[2] / l[0],
        left_velocity: l[1],
        right_pressure: r[2],
        right_temperature: r[2] / r[0],
        right_velocity: r[1],
        gas_constant: 1.0,
        heat_capacity_ratio: 1.4,
        operating_pressure: 0.0,
        time: 0.0,
    };
    for (l, r, p_star, u_star) in [
        ([1.0, 0.0, 1.0], [0.125, 0.0, 0.1], 0.30313, 0.92745),
        ([1.0, -2.0, 0.4], [1.0, 2.0, 0.4], 0.00189, 0.0),
        ([1.0, 0.0, 1000.0], [1.0, 0.0, 0.01], 460.894, 19.5975),
        ([1.0, 0.0, 0.01], [1.0, 0.0, 100.0], 46.0950, -6.19633),
        (
            [5.99924, 19.5975, 460.894],
            [5.99242, -6.19633, 46.0950],
            1691.64,
            8.68975,
        ),
    ] {
        let a = tube(l, r);
        let u = a.star_velocity().unwrap();
        assert!(
            (u - u_star).abs() < 2e-5 * u_star.abs().max(1.0),
            "u* = {u} against {u_star}"
        );
        // just left of the contact surface at t = 1
        let g = a.at_time(1.0).gas([u - 1e-9, 0.0, 0.0]).unwrap();
        assert!(
            (g.pressure / p_star - 1.0).abs() < 3e-3 && (g.velocity - u).abs() < 1e-12,
            "p* = {} against {p_star}",
            g.pressure
        );
        // the start: the two states
        let s = a.gas([-1e-9, 0.0, 0.0]).unwrap();
        assert_eq!((s.density, s.velocity, s.pressure), (l[0], l[1], l[2]));
        let s = a.gas([1e-9, 0.0, 0.0]).unwrap();
        assert_eq!((s.density, s.velocity, s.pressure), (r[0], r[1], r[2]));
        // far away the states are untouched
        let s = a.at_time(1.0).gas([-1e6, 0.0, 0.0]).unwrap();
        assert_eq!((s.density, s.pressure), (l[0], l[2]));
    }
    // the first test: 0.42632 and 0.26557 on the two sides of the contact
    // surface, 0.30313 between the waves (table 4.3)
    let state = |s: [f64; 3]| GasState {
        density: s[0],
        velocity: s[1],
        pressure: s[2],
    };
    let (l, r) = (state([1.0, 0.0, 1.0]), state([0.125, 0.0, 0.1]));
    let left = riemann(l, r, 1.4, 0.9).unwrap();
    let right = riemann(l, r, 1.4, 0.95).unwrap();
    assert!((left.density - 0.42632).abs() < 1e-5, "{}", left.density);
    assert!((right.density - 0.26557).abs() < 1e-5, "{}", right.density);
    assert!((left.pressure - 0.30313).abs() < 1e-5 && left.pressure == right.pressure);
    // the shock keeps mass, momentum and energy (Rankine–Hugoniot): its
    // speed from the mass balance is that of the momentum balance
    let ahead = riemann(l, r, 1.4, 10.0).unwrap();
    let s_mass = right.density * right.velocity / (right.density - ahead.density);
    let s_momentum = (right.density * right.velocity * right.velocity + right.pressure
        - ahead.pressure)
        / (right.density * right.velocity);
    assert!((s_mass / s_momentum - 1.0).abs() < 1e-12 && (s_mass - 1.75216).abs() < 1e-5);
    // two sides that move apart faster than 2 (a_L + a_R)/(γ − 1)
    assert!(riemann(state([1.0, -20.0, 0.4]), state([1.0, 20.0, 0.4]), 1.4, 0.0).is_none());
    assert!(
        tube([1.0, -20.0, 0.4], [1.0, 20.0, 0.4])
            .star_velocity()
            .is_none()
    );
}

/// The blending function of the shock flux: nothing up to the threshold,
/// all from twice the threshold, smooth and rising between.
#[test]
fn blending_function_is_smooth() {
    use foehncraft_flow::compressible::blending;
    assert_eq!(blending(0.0, 0.005), 0.0);
    assert_eq!(blending(0.005, 0.005), 0.0);
    assert_eq!(blending(0.01, 0.005), 1.0);
    assert_eq!(blending(1.0, 0.005), 1.0);
    assert!((blending(0.0075, 0.005) - 0.5).abs() < 1e-15);
    let mut last = 0.0;
    for i in 0..=100 {
        let b = blending(0.005 + 0.005 * f64::from(i) / 100.0, 0.005);
        assert!(b >= last && (0.0..=1.0).contains(&b));
        last = b;
    }
    // the slope is zero at both ends
    assert!(blending(0.005 + 1e-7, 0.005) < 1e-8);
    assert!(1.0 - blending(0.01 - 1e-7, 0.005) < 1e-8);
}

/// The largest pressure of the line behind the shock over the exact one
/// there, in units of the pressure jump of the shock, between half a cell
/// and twelve cells behind it.
fn nozzle_overshoot(pts: &[LinePoint], s: &nozzle::Shock) -> f64 {
    let p1 = nozzle::p_ratio(s.m1, GAMMA);
    let p2 = s.p02 * nozzle::p_ratio(nozzle::shock_m2(s.m1, GAMMA), GAMMA);
    pts.iter()
        .map(|q| (q.x / NOZZLE_L, (q.p + P_OP) / P_OP))
        .filter(|(x, _)| *x > s.x + 0.0125 && *x < s.x + 0.3)
        .map(|(x, p)| (p - nozzle::state(x, s, GAMMA).1) / (p2 - p1))
        .fold(0.0, f64::max)
}

/// V3 with the shock flux (`flux = "hybrid"`): the nozzle of
/// `nozzle_shock_stands_where_the_exact_flow_has_it` for four back
/// pressures (shocks of Mach 1.38 to 2.46). The shock stands within a
/// quarter of a cell of the exact place and the pressure behind it rises
/// over the exact one by at most 3 % of its jump; the pressure-based flux
/// leaves 15 to 22 % there. The mass flow stays the choked one. The run
/// lists the faces of the shock flux (CMP008).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn shock_flux_removes_the_ringing_behind_the_nozzle_shock() {
    let t = text("nozzle_shock.toml");
    let hybrid = with(
        &t,
        "[boundary.inlet]\n",
        "[compressible]\nflux = \"hybrid\"\n\n[boundary.inlet]\n",
    );
    let exact = nozzle_mass_flow();
    // measured: the shock +0.05, +0.20, +0.08 and −0.16 cells from the
    // exact place, the overshoot 1.3, 2.5, 0.8 and 0.9 % of the jump, 416
    // to 616 iterations
    for (pe, name) in [(0.6784, "a"), (0.5, "b"), (0.85, "c"), (0.95, "d")] {
        let text = with(
            &hybrid,
            "pressure = 68738.88",
            &format!("pressure = {}", pe * P_OP),
        );
        let case = parse(&text);
        let (rep, dir) = run_keep(&case, &format!("nozzle_hybrid_{name}"));
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        let s = &rep.solves[0];
        assert!(s.converged && s.iterations < 1200, "{pe}: {}", s.iterations);
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        assert!(
            (mass_flow(s, "outlet") / exact - 1.0).abs() < 1e-4,
            "{pe}: mass flow {}",
            mass_flow(s, "outlet")
        );
        let sh = nozzle::shock(pe, GAMMA);
        let xs = shock_position(&pts, &sh);
        assert!(
            (xs - sh.x).abs() < 0.3 * 0.025,
            "{pe}: shock at {xs} l, exact at {} l",
            sh.x
        );
        let over = nozzle_overshoot(&pts, &sh);
        assert!(over < 0.04, "{pe}: overshoot {over} of the jump");
        // the shock flux acted on the faces of the shock (measured 7 to
        // 11 of the 119) and the run says so
        let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
        assert_eq!(c.flux, foehncraft_flow::compressible::FluxForm::Hybrid);
        assert_eq!(c.blending_threshold, Some(0.005));
        assert_eq!(c.interior_faces, 119);
        assert!(
            (4..=16).contains(&c.shock_faces) && c.shock_faces_max >= c.shock_faces,
            "{pe}: {} faces",
            c.shock_faces
        );
        let lim = foehncraft_flow::limitations::of_run(&case, &rep);
        let l = lim
            .iter()
            .find(|l| l.code == diag::CMP_SHOCK_FLUX)
            .expect("CMP008 in the limitations");
        assert_eq!(l.feature.as_deref(), Some("compressible.hybrid_flux"));
        assert!(
            l.message.contains("of the 119 interior faces"),
            "{}",
            l.message
        );
    }
    // the pressure-based flux on the first of them (measured 19.8 % of the
    // jump; it lists no shock flux)
    let case = parse(&t);
    let (rep, dir) = run_keep(&case, "nozzle_ringing");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    let over = nozzle_overshoot(&pts, &nozzle::shock(0.6784, GAMMA));
    assert!(over > 0.12, "overshoot {over} of the jump");
    let c = rep.solves[0]
        .density
        .as_ref()
        .unwrap()
        .compressible
        .as_ref()
        .unwrap();
    assert_eq!(
        c.flux,
        foehncraft_flow::compressible::FluxForm::PressureBased
    );
    assert!(c.shock_faces == 0 && c.blending_threshold.is_none());
    assert!(
        foehncraft_flow::limitations::of_run(&case, &rep)
            .iter()
            .all(|l| l.code != diag::CMP_SHOCK_FLUX)
    );
}

/// A shock-tube run against the exact solution of its `[analytic]` table.
struct TubeErrors {
    /// The mean errors of the density, the velocity and the pressure along
    /// the tube, over the largest density, speed of sound and pressure of
    /// the two states.
    l1: [f64; 3],
    /// Where the pressure crosses the middle of the jump of the shock that
    /// runs to the right, in cells from the exact place.
    shock: Option<f64>,
    /// The largest pressure within twelve cells behind that shock over the
    /// exact pressure there, in units of its jump.
    overshoot: f64,
}

fn tube_errors(case: &FlowCase, pts: &[LinePoint], time: f64) -> TubeErrors {
    use foehncraft_flow::analytic::Analytic;
    let a = case.analytic.expect("an [analytic] table");
    let Analytic::ShockTube {
        position,
        left_pressure,
        left_temperature,
        right_pressure,
        right_temperature,
        gas_constant,
        heat_capacity_ratio: g,
        ..
    } = a
    else {
        panic!("no shock tube");
    };
    let p_op = case.fluid.conditions().pressure;
    let a = a.at_time(time);
    let rho = |p: f64, t: f64| p / (gas_constant * t);
    let scale = [
        rho(left_pressure, left_temperature).max(rho(right_pressure, right_temperature)),
        (g * gas_constant * left_temperature.max(right_temperature)).sqrt(),
        left_pressure.max(right_pressure),
    ];
    let exact: Vec<_> = pts
        .iter()
        .map(|q| a.gas([q.x, 0.0, 0.0]).unwrap())
        .collect();
    let mut l1 = [0.0; 3];
    for (q, e) in pts.iter().zip(&exact) {
        let p = q.p + p_op;
        l1[0] += (rho(p, q.t) - e.density).abs() / scale[0];
        l1[1] += (q.u - e.velocity).abs() / scale[1];
        l1[2] += (p - e.pressure).abs() / scale[2];
    }
    for e in &mut l1 {
        *e /= pts.len() as f64;
    }
    // the shock that runs to the right: the last jump of the exact
    // pressure along the tube
    let h = (pts[pts.len() - 1].x - pts[0].x) / (pts.len() - 1) as f64;
    let jump = exact
        .windows(2)
        .rposition(|w| (w[0].pressure - w[1].pressure).abs() > 1e-6 * scale[2]);
    let (mut shock, mut overshoot) = (None, 0.0_f64);
    if let Some(i) = jump.filter(|&i| exact[i].pressure > exact[i + 1].pressure) {
        let (behind, ahead) = (exact[i].pressure, exact[i + 1].pressure);
        let star = a.star_velocity().unwrap();
        // the exact place from the mass balance of the shock
        let speed = exact[i].density * (star - exact[i + 1].velocity)
            / (exact[i].density - exact[i + 1].density)
            + exact[i + 1].velocity;
        let xs = position + speed * time;
        let mid = 0.5 * (behind + ahead);
        shock = pts
            .windows(2)
            .rfind(|w| (w[0].p + p_op) >= mid && mid > (w[1].p + p_op))
            .map(|w| {
                let (pa, pb) = (w[0].p + p_op, w[1].p + p_op);
                (w[0].x + (mid - pa) / (pb - pa) * (w[1].x - w[0].x) - xs) / h
            });
        overshoot = pts
            .iter()
            .filter(|q| q.x < xs && q.x > xs - 12.0 * h)
            .map(|q| (q.p + p_op - behind) / (behind - ahead))
            .fold(0.0, f64::max);
    }
    TubeErrors {
        l1,
        shock,
        overshoot,
    }
}

fn run_tube(file: &str, pressure_based: bool) -> (FlowCase, FlowReport, TubeErrors) {
    let mut t = text(file);
    if pressure_based {
        t = with(&t, "flux = \"hybrid\"", "flux = \"pressure-based\"");
    }
    let case = parse(&t);
    let name = format!("{}_{pressure_based}", file.trim_end_matches(".toml"));
    let (rep, dir) = run_keep(&case, &name);
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    let time = case.time.unwrap().end_time.unwrap();
    let e = tube_errors(&case, &pts, time);
    (case, rep, e)
}

/// V2: the shock tube of Sod on 400 cells against the exact solution of
/// the Riemann problem, with the shock flux. The density, the velocity
/// and the pressure are those of the exact solution to 0.3 %, 0.5 % and
/// 0.2 % in the mean; the shock stands within a tenth of a cell and the
/// pressure behind it rises 2 % of its jump over the exact one. Every
/// time step is converged (under-relaxed outer iterations; no warning of
/// the mass account), so the closed tube keeps its mass and its total
/// energy to 10⁻⁷. The pressure-based flux has the same mean errors but
/// leaves an overshoot of a third of the jump and the shock half a cell
/// behind.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn sod_shock_tube_follows_the_exact_solution() {
    let (case, rep, e) = run_tube("shock_tube_sod.toml", false);
    let s = &rep.solves[0];
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    // measured 0.0026, 0.0050 and 0.0020
    assert!(
        e.l1[0] < 0.004 && e.l1[1] < 0.008 && e.l1[2] < 0.003,
        "mean errors {:?}",
        e.l1
    );
    // measured +0.02 cells and 1.7 % of the jump
    let shock = e.shock.expect("a shock");
    assert!(shock.abs() < 0.25, "shock {shock} cells off");
    assert!(e.overshoot < 0.04, "overshoot {}", e.overshoot);
    // the closed tube: mass (measured −2e-9 of it) and total energy
    // (measured −1.4e-10 J of 1.9 J of internal energy)
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!(
        (d.mass / d.mass_start - 1.0).abs() < 1e-7,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    assert!((e1 - e0).abs() < 1e-8, "total energy {e1} J against {e0} J");
    // the continuity of the last step (measured 4e-9)
    assert!(c.continuity.unwrap().abs() < 2e-7);
    // the shock flux: the faces of the shock (measured 11 of 399) …
    assert!(
        (5..=20).contains(&c.shock_faces) && c.shock_faces_max < 40,
        "{} faces, at most {}",
        c.shock_faces,
        c.shock_faces_max
    );
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    assert!(
        lim.iter().any(|l| l.code == diag::CMP_SHOCK_FLUX),
        "{lim:?}"
    );
    // … and the error norms of the run are those against the same exact
    // solution (the velocity over the largest speed)
    let n = s.errors.as_ref().unwrap();
    assert!(n.l2 < 0.06, "{}", n.l2);
    // the pressure-based flux: measured an overshoot of 34 % of the jump
    // and the shock −0.54 cells from its place
    let (_, _, p) = run_tube("shock_tube_sod.toml", true);
    assert!(p.overshoot > 0.2, "overshoot {}", p.overshoot);
    assert!(p.l1[0] < 0.004, "{:?}", p.l1);
}

/// V2: the other tubes with the shock flux. Lax (a strong contact
/// surface, the gas on the left moving), two rarefactions (no shock: the
/// flux stays off but for the start) and a pressure ratio of 30 at one
/// temperature (a shock of Mach 2.2, supersonic gas behind it).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn shock_tubes_follow_the_exact_solutions() {
    // measured: Lax 0.0135, 0.0027, 0.0029, the shock +0.01 cells, 6.5 %;
    // two rarefactions 0.0035, 0.0049, 0.0035; the strong shock 0.0025,
    // 0.0066, 0.0016, +0.06 cells, 6.2 %. Every step converges: no
    // warning of the mass account (measured 3e-9 at most)
    for (file, band, shock) in [
        ("shock_tube_lax.toml", [0.02, 0.004, 0.0045], true),
        (
            "shock_tube_two_rarefactions.toml",
            [0.0055, 0.0075, 0.0055],
            false,
        ),
        ("shock_tube_strong.toml", [0.004, 0.01, 0.0025], true),
    ] {
        let (_, rep, e) = run_tube(file, false);
        assert!(rep.failures.is_empty(), "{file}: {:?}", rep.failures);
        assert!(rep.warnings.is_empty(), "{file}: {:?}", rep.warnings);
        assert!(
            e.l1.iter().zip(band).all(|(e, b)| *e < b),
            "{file}: mean errors {:?}",
            e.l1
        );
        let c = rep.solves[0]
            .density
            .as_ref()
            .unwrap()
            .compressible
            .as_ref()
            .unwrap();
        assert!(c.continuity.unwrap().abs() < 1e-6, "{file}");
        if shock {
            let x = e.shock.expect("a shock");
            assert!(x.abs() < 0.25, "{file}: shock {x} cells off");
            assert!(e.overshoot < 0.1, "{file}: overshoot {}", e.overshoot);
            assert!(c.shock_faces >= 4, "{file}: {} faces", c.shock_faces);
        } else {
            assert!(e.shock.is_none());
            // (measured 4 faces at the end, 8 at most)
            assert!(c.shock_faces_max < 20, "{file}: {}", c.shock_faces_max);
        }
    }
}

/// The shock flux in two dimensions: the plane nozzle of stage AS3 (2880
/// cells, the shock across 24 rows of cells) converges with it and keeps
/// the mass flow of the pressure-based flux. Every face of a cell in the
/// shock carries the flux, also the faces along the shock; with the faces
/// across the shock alone the run diverged in 130 iterations.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn shock_flux_holds_a_plane_shock() {
    let t = text("nozzle_plane.toml");
    let hybrid = with(
        &t,
        "[boundary.inlet]\n",
        "[compressible]\nflux = \"hybrid\"\n\n[boundary.inlet]\n",
    );
    let a = run_case(&parse(&hybrid), "plane_hybrid");
    let b = run_case(&parse(&t), "plane_pressure_based");
    let (sa, sb) = (&a.solves[0], &b.solves[0]);
    // measured 932 and 661 iterations
    assert!(sa.converged && sa.iterations < 1900, "{}", sa.iterations);
    assert!(sb.converged);
    assert!(a.failures.is_empty(), "{:?}", a.failures);
    let (ma, mb) = (mass_flow(sa, "outlet"), mass_flow(sb, "outlet"));
    assert!((ma / mb - 1.0).abs() < 1e-4, "mass flows {ma} and {mb}");
    assert!((mass_flow(sa, "inlet") + ma).abs() < 1e-6 * ma.abs());
    let c = sa.density.as_ref().unwrap().compressible.as_ref().unwrap();
    // (the faces of about three columns of cells)
    assert!(
        c.shock_faces > 50 && 10 * c.shock_faces < c.interior_faces,
        "{} of {} faces",
        c.shock_faces,
        c.interior_faces
    );
}

/// V6 with the shock flux switched on: at Mach 0.003 the pressure switch
/// is far below its threshold, the flux never acts and the run is the
/// pressure-based one bit for bit.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn shock_flux_is_off_at_low_mach() {
    let t = text("cavity_re100_compressible.toml");
    let hybrid = with(
        &t,
        "\ndensity = \"compressible\"\n",
        "\ndensity = \"compressible\"\n\n[compressible]\nflux = \"hybrid\"\n",
    );
    let case = parse(&hybrid);
    let a = run_case(&case, "cavity_hybrid");
    let b = run_case(&parse(&t), "cavity_pressure_based");
    let (sa, sb) = (&a.solves[0], &b.solves[0]);
    assert!(sa.converged && sa.iterations == sb.iterations);
    let (ra, rb) = (
        sa.reference.as_ref().unwrap(),
        sb.reference.as_ref().unwrap(),
    );
    assert!(
        ra.u.iter().zip(&rb.u).all(|(x, y)| x.1 == y.1)
            && ra.v.iter().zip(&rb.v).all(|(x, y)| x.1 == y.1),
        "the centre lines differ"
    );
    let c = sa.density.as_ref().unwrap().compressible.as_ref().unwrap();
    assert_eq!(c.flux, foehncraft_flow::compressible::FluxForm::Hybrid);
    assert!(c.shock_faces == 0 && c.shock_faces_max == 0);
    let lim = foehncraft_flow::limitations::of_run(&case, &a);
    assert!(
        lim.iter().all(|l| l.code != diag::CMP_SHOCK_FLUX),
        "{lim:?}"
    );
}

/// The keys of stage AS3b where they do not belong: a blending threshold
/// without the hybrid flux or without a size, a flux name that does not
/// exist, and a shock tube without the all-speed form, with a state that
/// is no gas, or with two sides that leave a vacuum.
#[test]
fn shock_flux_settings_are_checked() {
    let n = text("nozzle_shock.toml");
    let at = "[boundary.inlet]\n";
    let (code, msg) = refused(&with(
        &n,
        at,
        "[compressible]\nblending_threshold = 0.01\n\n[boundary.inlet]\n",
    ));
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(msg.contains("blending_threshold"), "{msg}");
    for bad in ["0.0", "-0.01"] {
        let (code, msg) = refused(&with(
            &n,
            at,
            &format!(
                "[compressible]\nflux = \"hybrid\"\nblending_threshold = {bad}\n\n\
                 [boundary.inlet]\n"
            ),
        ));
        assert_eq!(code, diag::CASE_RANGE, "{bad}: {msg}");
    }
    let (code, msg) = refused(&with(
        &n,
        at,
        "[compressible]\nflux = \"central\"\n\n[boundary.inlet]\n",
    ));
    assert!(
        msg.contains("flux") || msg.contains("central"),
        "{code}: {msg}"
    );
    // the shock tube
    let t = text("shock_tube_sod.toml");
    let low = with(
        &with(&t, "density = \"compressible\"", "density = \"variable\""),
        "[compressible]\nflux = \"hybrid\"\n",
        "",
    );
    let (code, msg) = refused(&low);
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(msg.contains("shock-tube"), "{msg}");
    for (from, to, key) in [
        (
            "right_pressure = 10132.5",
            "right_pressure = -1.0",
            "right_pressure",
        ),
        (
            "left_temperature = 300.0",
            "left_temperature = 0.0",
            "left_temperature",
        ),
        (
            "gas_constant = 287.0550228",
            "gas_constant = 0.0",
            "gas_constant",
        ),
        (
            "heat_capacity_ratio = 1.3998287",
            "heat_capacity_ratio = 1.0",
            "heat_capacity_ratio",
        ),
        // 2 (a_L + a_R)/(γ − 1) is 3288 m/s for these two states
        (
            "right_temperature = 240.0",
            "right_temperature = 240.0\nright_velocity = 3400.0",
            "vacuum",
        ),
    ] {
        let (code, msg) = refused(&with(&t, from, to));
        assert_eq!(code, diag::CASE_RANGE, "{key}: {msg}");
        assert!(msg.contains(key), "{key}: {msg}");
    }
    // without a [time] table the transient solution is refused
    let (_, msg) = refused(&t[..t.find("[time]").unwrap()]);
    assert!(msg.contains("transient") || msg.contains("[time]"), "{msg}");
}
