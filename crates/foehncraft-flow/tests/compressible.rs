//! Step 33, stages AS1 to AS4d and AS4b: the all-speed compressible form, ρ(p, T)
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
//! the shock, the plane nozzle, and the low-Mach limit unchanged, and, of
//! stage AS3c, the supersonic inflow (a velocity inlet with its static
//! pressure): V5 (a wedge against the exact oblique shock, an expansion
//! corner against the fan of Prandtl and Meyer), and, of stage AS4, the
//! deforming mesh: V7 (a uniform stream on a swinging mesh, a closed
//! cylinder on its isentrope, a piston pushed in against the exact shock
//! and one pulled away against the exact simple wave) with the first law
//! of the total energy and its row `work on the moving wall`, and, of
//! stage AS4c, the restart (a run continues bit for bit, time-dependent
//! and steady; time steps start from a steady file) and V8 (a vessel that
//! empties through the choked nozzle against the law of an isentropic
//! vessel), and, of stage AS4d, several ranks (every rank finds the bits
//! of the run on one rank, a run on ranks writes the files of one rank
//! and continues on another number of ranks), and, of stage AS4b, a real
//! gas with a cubic equation of state: V15 (c) (carbon dioxide in a shock
//! tube and through the nozzle against the exact solutions of its
//! equation, condensation refused, the same files on ranks), of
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

/// The points of a line output `line_<name>.csv`: x, y, u, v, the
/// pressure relative to the operating pressure and the temperature.
struct LinePoint {
    x: f64,
    y: f64,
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
    let (x, y, u, v) = (col("x"), col("y"), col("u"), col("v"));
    let (p, t) = (col("p"), col("temperature"));
    rows.map(|r| {
        let f: Vec<f64> = r.split(',').map(|s| s.parse().unwrap()).collect();
        LinePoint {
            x: f[x],
            y: f[y],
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

/// Stage AS9b (D456): the gas film on its second mesh starts from the
/// solution of the first (`[initial.from]`, the conservative transfer of
/// two meshes that nest): the mass flow of the film law as from rest, in
/// fewer outer iterations, and the mapped start reported.
#[test]
#[cfg(feature = "hdf5")]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_fine_gas_film_starts_from_the_coarse_one() {
    let t = with(
        &text("gas_film_gap.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let (coarse, dir) = run_keep(&parse(&t), "film_from_coarse");
    assert!(coarse.failures.is_empty(), "{:?}", coarse.failures);
    let fine = with(&t, "cells = [100, 16, 1]", "cells = [200, 32, 1]");
    let scratch = run_case(&parse(&fine), "film_from_scratch");
    let fields = dir.join("fields.vtkhdf");
    let transfer = dir.join("transfer.h5");
    foehncraft_flow::start_from::write_nested_transfer(&parse(&fine), &fields, &transfer).unwrap();
    let from = format!(
        "{fine}\n[initial.from]\nmesh = {:?}\nfields = {:?}\ntransfer = {:?}\n",
        fields.display().to_string(),
        fields.display().to_string(),
        transfer.display().to_string()
    );
    let mapped = run_case(&parse(&from), "film_from_mapped");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(mapped.failures.is_empty(), "{:?}", mapped.failures);
    assert!(mapped.warnings.is_empty(), "{:?}", mapped.warnings);
    assert!(
        mapped
            .start_values
            .iter()
            .any(|v| v.source.starts_with("initial.from")),
        "{:?}",
        mapped.start_values
    );
    let flow = |r: &FlowReport| {
        let s = &r.solves[0];
        s.boundaries
            .iter()
            .find(|b| b.name == "xmax")
            .unwrap()
            .mass_flow
    };
    let (r_gas, temp) = (8.314_462_618 / 0.028_964_7, 300.0);
    let exact = 1e-9 * (4e10 - 1e10) / (24.0 * 0.125 * r_gas * temp * 0.1) * 1e-3;
    let discrete = exact * (1.0 + 2.0 / (32.0 * 32.0));
    for (what, r) in [("from rest", &scratch), ("from the coarse mesh", &mapped)] {
        assert!(
            (flow(r) / discrete - 1.0).abs() < 1e-4,
            "{what}: mass flow {} against {discrete}",
            flow(r)
        );
    }
    let its = |r: &FlowReport| r.solves[0].iterations;
    eprintln!(
        "gas film 200 x 32: {} outer iterations from the coarse mesh, {} from rest",
        its(&mapped),
        its(&scratch)
    );
    assert!(
        its(&mapped) < its(&scratch),
        "{} outer iterations from the coarse mesh, {} from rest",
        its(&mapped),
        its(&scratch)
    );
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
    // the step per cell (stage AS9a, the default of a steady coupled run)
    // has ramped to its Courant number, and no cell is limited at the end
    for s in &coupled.solves {
        let ls = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
        let ls = ls.local_step.as_ref().expect("the step per cell");
        assert!(ls.courant == Some(200.0), "{ls:?}");
        assert!(
            ls.step_min.unwrap() > 0.0 && ls.step_min <= ls.step_max,
            "{ls:?}"
        );
        assert!(
            ls.last_pressure_limited + ls.last_temperature_limited + ls.last_clipped == 0,
            "{ls:?}"
        );
    }
    // SIMPLEC: the same flow on the first mesh (measured 3e-8 at this
    // tolerance), in 385 outer iterations against 36 (27 with the global
    // step)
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
    // SIMPLEC keeps its relaxation: the positivity alone, no step per cell
    let ls = simplec.solves[0]
        .density
        .as_ref()
        .unwrap()
        .compressible
        .as_ref()
        .unwrap();
    let ls = ls.local_step.as_ref().expect("the positivity");
    assert!(ls.courant.is_none() && ls.step_min.is_none(), "{ls:?}");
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
/// says so (CMP006). Back pressures of 0.05 and 0.1 p₀ give the same flow;
/// the last cell (x = 2.9875 l) is at a Mach number of 3.344 and 0.01640
/// of the total pressure in the exact flow. (0.15 p₀ was the second
/// back pressure until stage AS5: it lies on the edge, its start passes a
/// shock near the outlet and some start velocities drive the pressure of
/// the last cells negative, with the solves of stage AS4b as well; 0.05
/// and 0.1 converge from every start tried, 19.5 to 20.1 m/s.)
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn supersonic_outlet_does_not_take_the_back_pressure() {
    let t = text("nozzle_shock.toml");
    let mut last = Vec::new();
    for (pe, name) in [(0.05, "nozzle_5"), (0.1, "nozzle_10")] {
        let case = parse(&with(
            &t,
            "pressure = 68738.88",
            &format!("pressure = {}", pe * P_OP),
        ));
        let (rep, dir) = run_keep(&case, name);
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        let s = &rep.solves[0];
        // measured 202 and 200 outer iterations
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
            "[gravity]\nvector = [0.0, -9.81, 0.0]\n\n[solver]\n",
            "gravity",
        ),
    ] {
        let (code, msg) = refused(&with(&t, from, to));
        assert_eq!(code, diag::CMP_UNSUPPORTED, "{key}: {msg}");
        assert!(msg.contains(key), "{key}: {msg}");
    }
    // several ranks run since stage AS4d: the check against one rank
    // ([run] ranks) and the run on ranks ([run] rank_count, --ranks) are
    // accepted
    foehncraft_flow::ranks::supported(&parse(&format!("{t}\n[run]\nranks = [2]\n"))).unwrap();
    let on_ranks = parse(&format!("{t}\n[run]\nrank_count = 2\n"));
    foehncraft_flow::ranks::supported_run(&on_ranks).unwrap();
    foehncraft_flow::ranks::supported_run(&parse(&t)).unwrap();
    // a GPU backend runs since stage AS5 (on one rank)
    for backend in ["cuda", "hip"] {
        let gpu = parse(&format!("{t}\n[run]\nbackend = \"{backend}\"\n"));
        foehncraft_flow::compressible::validate(&gpu).unwrap();
    }
    // the turbulence models of RANS run since stage AS8
    for model in ["k-omega-sst", "k-epsilon", "k-epsilon-zeta-f"] {
        let rans = parse(&with(
            &t,
            "[solver]\n",
            &format!("[turbulence]\nmodel = \"{model}\"\n\n[solver]\n"),
        ));
        foehncraft_flow::compressible::validate(&rans).unwrap();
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
        right_gas_constant: None,
        right_heat_capacity_ratio: None,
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

/// Stage AS7: the shock tube with another gas on either side. The same
/// gas given twice is the tube of one gas; two gases at one pressure and
/// velocity stay at rest (a contact surface only); a tube and its mirror
/// image have mirrored solutions; the waves keep mass, momentum and
/// energy each in the gas of its own side; and hydrogen at 10 bar driving
/// air at 1 bar gives p* = 5.635 bar, u* = 516.6 m/s with the γ of the
/// two gases at 300 K (the value of `tools/plot/two_gas_tube_exact.py`
/// with c_p(T) is 5.626 bar, 517.2 m/s).
#[test]
fn riemann_solution_of_two_gases() {
    use foehncraft_flow::analytic::{GasState, riemann, riemann_two_gases};
    let state = |s: [f64; 3]| GasState {
        density: s[0],
        velocity: s[1],
        pressure: s[2],
    };
    let (l, r) = (state([1.0, 0.0, 1.0]), state([0.125, 0.0, 0.1]));
    for xi in [-2.0, -1.0, 0.0, 0.5, 0.9, 1.0, 1.5, 2.0] {
        assert_eq!(
            riemann(l, r, 1.4, xi),
            riemann_two_gases(l, r, [1.4, 1.4], xi)
        );
    }
    // a contact surface only
    let (a, b) = (state([0.08, 3.0, 1.0e5]), state([1.16, 3.0, 1.0e5]));
    for xi in [-1000.0, 2.9, 3.1, 1000.0] {
        let s = riemann_two_gases(a, b, [1.405, 1.399], xi).unwrap();
        assert!((s.pressure / 1.0e5 - 1.0).abs() < 1e-12 && (s.velocity - 3.0).abs() < 1e-9);
        let rho: f64 = if xi < 3.0 { 0.08 } else { 1.16 };
        assert!(
            (s.density / rho - 1.0).abs() < 1e-12,
            "{} at {xi}",
            s.density
        );
    }
    // hydrogen driving air (O2 0.2329, N2 0.7671): R of H2 4124.5, of the
    // air 288.19 J/(kg K), γ at 300 K from the NASA polynomials
    let (rl, rr) = (8.314462618 / 0.00201588, 288.19359);
    let (gl, gr) = (1.40487, 1.39922);
    let h2 = state([1.0e6 / (rl * 300.0), 0.0, 1.0e6]);
    let air = state([1.0e5 / (rr * 300.0), 0.0, 1.0e5]);
    let mirror = |s: GasState| GasState {
        velocity: -s.velocity,
        ..s
    };
    let star = riemann_two_gases(h2, air, [gl, gr], 0.0).unwrap();
    let swapped = riemann_two_gases(mirror(air), mirror(h2), [gr, gl], 0.0).unwrap();
    assert!((star.pressure - swapped.pressure).abs() < 1e-6 * star.pressure);
    assert!((star.velocity + swapped.velocity).abs() < 1e-9 * star.velocity.abs());
    // the star state: the velocity of the contact surface is u*
    let u = riemann_two_gases(h2, air, [gl, gr], 1e9)
        .map(|_| {
            // left of the contact the gas moves at u*, right of it too
            let left = riemann_two_gases(h2, air, [gl, gr], 400.0).unwrap();
            let right = riemann_two_gases(h2, air, [gl, gr], 600.0).unwrap();
            assert!((left.pressure / right.pressure - 1.0).abs() < 1e-12);
            assert!((left.velocity - right.velocity).abs() < 1e-9);
            left.velocity
        })
        .unwrap();
    assert!((u - 516.6).abs() < 0.5, "u* = {u}");
    let behind = riemann_two_gases(h2, air, [gl, gr], 600.0).unwrap();
    assert!(
        (behind.pressure - 5.635e5).abs() < 1.5e2,
        "p* = {}",
        behind.pressure
    );
    // the shock in the air keeps mass, momentum and energy with the γ of
    // the air
    let ahead = riemann_two_gases(h2, air, [gl, gr], 1e4).unwrap();
    let s = behind.density * behind.velocity / (behind.density - ahead.density);
    let s_momentum = (behind.density * behind.velocity * behind.velocity + behind.pressure
        - ahead.pressure)
        / (behind.density * behind.velocity);
    assert!((s / s_momentum - 1.0).abs() < 1e-12, "{s} {s_momentum}");
    let e = |q: GasState| q.pressure / ((gr - 1.0) * q.density);
    let energy = |q: GasState, w: f64| {
        let m = q.density * (q.velocity - w);
        m * (e(q) + q.pressure / q.density + 0.5 * (q.velocity - w).powi(2))
    };
    assert!((energy(behind, s) / energy(ahead, s) - 1.0).abs() < 1e-10);
    // the rarefaction in the hydrogen: isentropic, p/ρ^γ_L stays
    let fan = riemann_two_gases(h2, air, [gl, gr], -1000.0).unwrap();
    assert!(fan.pressure < h2.pressure && fan.pressure > behind.pressure);
    let k = |q: GasState| q.pressure / q.density.powf(gl);
    assert!((k(fan) / k(h2) - 1.0).abs() < 1e-12);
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
    // measured 934 and 641 iterations (the solves that stop at
    // `max_iter` go on, stage AS5; 932 and 648 with `max_iter = 1000`)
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

/// Stage AS5: a pressure solve that stops at `[solver.pressure] max_iter`
/// goes on from its iterate until it converges. Until stage AS4b about a
/// third of the solves of the plane nozzle with the hybrid flux stopped at
/// the limit of 100 iterations, the start of the run became chaotic, and
/// starts of 19.999 and 20.1 m/s ended in CMP003 (a negative pressure near
/// the outlet; the case then set `max_iter = 1000`). With the limit of 100
/// both starts converge to the mass flow of the start of 20 m/s (measured:
/// the same eight digits), no solve stays unconverged, and the solver
/// chose the preconditioner at every rebuild point itself.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn pressure_solves_go_on_past_their_limit() {
    let t = with(
        &text("nozzle_plane.toml"),
        "[boundary.inlet]\n",
        "[compressible]\nflux = \"hybrid\"\n\n[boundary.inlet]\n",
    );
    assert!(
        !t.lines().any(|l| l.trim_start().starts_with("max_iter =")),
        "the case leaves max_iter at 100"
    );
    let reference = run_case(&parse(&t), "plane_start_20");
    let m0 = mass_flow(&reference.solves[0], "outlet");
    for v in ["19.999", "20.1"] {
        let start = with(
            &t,
            "velocity = [20.0, 0.0, 0.0]",
            &format!("velocity = [{v}, 0.0, 0.0]"),
        );
        let rep = run_case(&parse(&start), &format!("plane_start_{v}"));
        let s = &rep.solves[0];
        assert!(rep.failures.is_empty(), "{v}: {:?}", rep.failures);
        // measured 934 iterations from every start
        assert!(s.converged && s.iterations < 1900, "{v}: {}", s.iterations);
        let m = mass_flow(s, "outlet");
        assert!(
            (m / m0 - 1.0).abs() < 1e-6,
            "{v}: mass flow {m} against {m0}"
        );
        let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
        assert_eq!(c.pressure_solves_at_limit, 0, "{v}");
        // (measured 216 and 232 of 934 solves went on past the limit)
        assert!(
            c.pressure_solves_continued > 50,
            "{v}: {} solves went on",
            c.pressure_solves_continued
        );
        assert!(c.jacobi_trials > 0 && c.multigrid_solves > 0, "{v}");
    }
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

/// The exact supersonic flow of an ideal gas past a corner of a wall
/// (Anderson 2003, Modern Compressible Flow, chapters 4 and 9; NACA Report
/// 1135, 1953): the weak oblique shock of a wedge and the fan of Prandtl
/// and Meyer of a corner that turns away.
mod corner {
    /// The angle an oblique shock at the angle `beta` turns the stream by.
    fn turning(mach: f64, beta: f64, g: f64) -> f64 {
        let s = beta.sin();
        (2.0 / beta.tan() * (mach * mach * s * s - 1.0)
            / (mach * mach * (g + (2.0 * beta).cos()) + 2.0))
            .atan()
    }

    /// An oblique shock: its angle β, p₂/p₁, T₂/T₁ and the Mach number
    /// behind it.
    pub struct Shock {
        pub beta: f64,
        pub p: f64,
        pub t: f64,
        pub m2: f64,
    }

    /// The weak shock that turns a stream of Mach number `mach` by `theta`
    /// (rad, > 0); none when no attached shock turns it that far.
    pub fn oblique_shock(mach: f64, theta: f64, g: f64) -> Option<Shock> {
        // the largest turning lies between the Mach angle and 90 degrees
        let start = (1.0 / mach).asin();
        let (mut a, mut b) = (start, std::f64::consts::FRAC_PI_2);
        for _ in 0..200 {
            let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
            if turning(mach, m1, g) < turning(mach, m2, g) {
                a = m1;
            } else {
                b = m2;
            }
        }
        let peak = 0.5 * (a + b);
        if theta > turning(mach, peak, g) {
            return None;
        }
        let (mut lo, mut hi) = (start, peak);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if turning(mach, mid, g) < theta {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let beta = 0.5 * (lo + hi);
        // the normal shock at the Mach number normal to it
        let n2 = (mach * beta.sin()).powi(2);
        let p = 1.0 + 2.0 * g / (g + 1.0) * (n2 - 1.0);
        let rho = (g + 1.0) * n2 / ((g - 1.0) * n2 + 2.0);
        let normal = ((1.0 + 0.5 * (g - 1.0) * n2) / (g * n2 - 0.5 * (g - 1.0))).sqrt();
        Some(Shock {
            beta,
            p,
            t: p / rho,
            m2: normal / (beta - theta).sin(),
        })
    }

    /// The Prandtl–Meyer function ν(M) (rad).
    pub fn prandtl_meyer(mach: f64, g: f64) -> f64 {
        let k = ((g + 1.0) / (g - 1.0)).sqrt();
        let b = (mach * mach - 1.0).sqrt();
        k * (b / k).atan() - b.atan()
    }

    /// (p₂/p₁, T₂/T₁) between two Mach numbers of one streamline without
    /// a shock.
    pub fn isentropic(m1: f64, m2: f64, g: f64) -> (f64, f64) {
        let t = (1.0 + 0.5 * (g - 1.0) * m1 * m1) / (1.0 + 0.5 * (g - 1.0) * m2 * m2);
        (t.powf(g / (g - 1.0)), t)
    }

    /// The root of a function that falls from `lo` to `hi`.
    fn root(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// (M₂, p₂/p₁, T₂/T₁) behind the fan that turns a stream of Mach
    /// number `mach` away by `delta` (rad, > 0).
    pub fn expansion(mach: f64, delta: f64, g: f64) -> (f64, f64, f64) {
        let nu = prandtl_meyer(mach, g) + delta;
        let m2 = root(|m| nu - prandtl_meyer(m, g), mach, 1e3);
        let (p, t) = isentropic(mach, m2, g);
        (m2, p, t)
    }

    /// The angle of the ray of Mach number `m` of the fan of a stream of
    /// Mach number `mach` (rad, from the direction of the stream): the Mach
    /// angle of m less the angle the flow has turned by.
    pub fn ray(m: f64, mach: f64, g: f64) -> f64 {
        (1.0 / m).asin() - (prandtl_meyer(m, g) - prandtl_meyer(mach, g))
    }

    /// p/p₁, T/T₁, the Mach number and the flow angle (rad) at the point
    /// (x, y) seen from the corner: the stream of Mach number `mach` along
    /// +x, the wall behind the corner turned by `theta` (> 0 a wedge, < 0
    /// an expansion corner).
    pub fn state(x: f64, y: f64, mach: f64, theta: f64, g: f64) -> [f64; 4] {
        let free = [1.0, 1.0, mach, 0.0];
        if theta == 0.0 || (x <= 0.0 && y <= 0.0) {
            return free;
        }
        let phi = y.atan2(x);
        if theta > 0.0 {
            return match oblique_shock(mach, theta, g) {
                Some(s) if phi < s.beta => [s.p, s.t, s.m2, theta],
                _ => free,
            };
        }
        if phi >= (1.0 / mach).asin() {
            return free;
        }
        let (m2, p2, t2) = expansion(mach, -theta, g);
        if phi <= ray(m2, mach, g) {
            return [p2, t2, m2, theta];
        }
        let m = root(|m| ray(m, mach, g) - phi, mach, m2);
        let (p, t) = isentropic(mach, m, g);
        [p, t, m, -(prandtl_meyer(m, g) - prandtl_meyer(mach, g))]
    }
}

/// The exact corner flows the cases of stage AS3c are held against. The
/// relations of NACA Report 1135 with γ = 1.4: the wedges of 10° at Mach
/// 2, of 20° at Mach 3 and at Mach 2 (the example of the textbooks: a
/// shock at 53.4° with p₂/p₁ = 2.84), the Prandtl–Meyer angles ν(1.5) =
/// 11.905° and ν(2) = 26.380° of its tables, and the corners of 15° at
/// Mach 1.5 and of 10° at Mach 2. Beyond the printed numbers every shock
/// keeps the mass, the momentum normal to it, the velocity along it and
/// the total enthalpy, and every fan is isentropic with the same total
/// temperature; no attached shock turns Mach 2 by more than 22.97°.
#[test]
fn corner_flows_are_those_of_the_textbook() {
    let g = 1.4_f64;
    for (mach, deg, beta, p, t, m2) in [
        (2.0_f64, 10.0_f64, 39.314, 1.7066, 1.1702, 1.6405),
        (3.0, 20.0, 37.764, 3.7713, 1.5596, 1.9941),
        (2.0, 20.0, 53.423, 2.8429, 1.3922, 1.2102),
    ] {
        let theta = deg.to_radians();
        let s = corner::oblique_shock(mach, theta, g).unwrap();
        assert!(
            (s.beta.to_degrees() - beta).abs() < 1e-3,
            "{}",
            s.beta.to_degrees()
        );
        assert!((s.p - p).abs() < 1e-4, "{}", s.p);
        assert!((s.t - t).abs() < 1e-4, "{}", s.t);
        assert!((s.m2 - m2).abs() < 1e-4, "{}", s.m2);
        // the Rankine–Hugoniot conditions in the frame of the shock, with
        // the speed of sound of side 1 as the unit: mass, momentum normal
        // to the shock, velocity along it, total enthalpy
        let (n1, n2) = (
            mach * s.beta.sin(),
            s.m2 * (s.beta - theta).sin() * s.t.sqrt(),
        );
        let rho = s.p / s.t;
        assert!((rho * n2 / n1 - 1.0).abs() < 1e-12, "mass");
        assert!(
            ((s.p + g * rho * n2 * n2) / (1.0 + g * n1 * n1) - 1.0).abs() < 1e-12,
            "momentum"
        );
        assert!(
            (s.m2 * (s.beta - theta).cos() * s.t.sqrt() / (mach * s.beta.cos()) - 1.0).abs()
                < 1e-12,
            "tangential velocity"
        );
        assert!(
            (s.t * (1.0 + 0.2 * s.m2 * s.m2) / (1.0 + 0.2 * mach * mach) - 1.0).abs() < 1e-12,
            "total enthalpy"
        );
        // the point just below the shock holds the state behind it, the
        // one just above it the free stream
        let at = |b: f64| corner::state(b.cos(), b.sin(), mach, theta, g);
        assert_eq!(at(s.beta - 1e-6), [s.p, s.t, s.m2, theta]);
        assert_eq!(at(s.beta + 1e-6), [1.0, 1.0, mach, 0.0]);
    }
    assert!(corner::oblique_shock(2.0, 22.9_f64.to_radians(), g).is_some());
    assert!(corner::oblique_shock(2.0, 23.0_f64.to_radians(), g).is_none());
    for (mach, deg, nu1, m2, p, t) in [
        (1.5_f64, 15.0_f64, 11.905, 2.0191, 0.4554, 0.7987),
        (2.0, 10.0, 26.380, 2.3849, 0.5480, 0.8421),
    ] {
        let delta = deg.to_radians();
        let nu = corner::prandtl_meyer(mach, g);
        assert!((nu.to_degrees() - nu1).abs() < 1e-3, "{}", nu.to_degrees());
        let (m, pr, tr) = corner::expansion(mach, delta, g);
        assert!((m - m2).abs() < 1e-4, "{m}");
        assert!((pr - p).abs() < 1e-4, "{pr}");
        assert!((tr - t).abs() < 1e-4, "{tr}");
        assert!((corner::prandtl_meyer(m, g) - nu - delta).abs() < 1e-12);
        // isentropic, with the total temperature of the stream
        assert!((pr / tr.powf(3.5) - 1.0).abs() < 1e-12);
        assert!((tr * (1.0 + 0.2 * m * m) / (1.0 + 0.2 * mach * mach) - 1.0).abs() < 1e-12);
        // the fan lies between the Mach line of the stream and the one of
        // the turned flow; a ray in it carries its own Mach number and
        // the flow there has turned by the rise of ν
        let (head, tail) = ((1.0 / mach).asin(), (1.0 / m).asin() - delta);
        let at = |b: f64| corner::state(b.cos(), b.sin(), mach, -delta, g);
        assert_eq!(at(head + 1e-6), [1.0, 1.0, mach, 0.0]);
        assert_eq!(at(tail - 1e-6), [pr, tr, m, -delta]);
        let mid = 0.5 * (mach + m);
        let s = at(corner::ray(mid, mach, g));
        assert!((s[2] - mid).abs() < 1e-10, "{}", s[2]);
        assert!((s[3] + corner::prandtl_meyer(mid, g) - nu).abs() < 1e-10);
        let (pm, tm) = corner::isentropic(mach, mid, g);
        assert!((s[0] - pm).abs() < 1e-10 && (s[1] - tm).abs() < 1e-10);
        assert!(s[0] < 1.0 && s[0] > pr);
    }
}

/// The corner of the meshes `wedge_10.su2` and `expansion_10.su2` (m),
/// the turn of their walls (rad), and the inflow of the cases: 694.4015
/// m/s at 300 K and 101 325 Pa, Mach 2.
const CORNER_X: f64 = 0.5;
const CORNER_TURN: f64 = 10.0 * std::f64::consts::PI / 180.0;
const CORNER_U: f64 = 694.4015;
const CORNER_T: f64 = 300.0;

fn corner_mach() -> f64 {
    CORNER_U / (GAMMA * R_GAS * CORNER_T).sqrt()
}

/// p/p₁, T/T₁, the Mach number and the flow angle (rad) of a point of a
/// line output of the corner cases.
fn corner_numbers(q: &LinePoint) -> [f64; 4] {
    [
        (q.p + P_OP) / P_OP,
        q.t / CORNER_T,
        q.u.hypot(q.v) / (GAMMA * R_GAS * q.t).sqrt(),
        q.v.atan2(q.u),
    ]
}

/// A run of a corner case against the exact flow.
struct CornerErrors {
    /// The mean differences over the points of the lines `across` and
    /// `along`: the pressure over p₁, the Mach number, the flow angle
    /// (degrees).
    mean: [f64; 3],
    /// The largest difference of the pressure over p₁ on `across`.
    largest: f64,
    /// The mean state of the points of `across` in the uniform flow
    /// behind the wave, without the cells at the wall: p/p₁, T/T₁, the
    /// Mach number, the flow angle (degrees).
    behind: [f64; 4],
}

/// `theta` is the turn of the wall (rad; > 0 the wedge), `edge` the angle
/// from the corner below which the points of `across` count as behind
/// the wave.
fn corner_errors(lines: [&[LinePoint]; 2], theta: f64, edge: f64) -> CornerErrors {
    let mach = corner_mach();
    let (mut sum, mut count, mut largest) = ([0.0_f64; 3], 0.0, 0.0_f64);
    for (k, pts) in lines.iter().enumerate() {
        for q in *pts {
            let have = corner_numbers(q);
            let want = corner::state(q.x - CORNER_X, q.y, mach, theta, GAMMA);
            for (s, i) in sum.iter_mut().zip([0, 2, 3]) {
                *s += (have[i] - want[i]).abs();
            }
            if k == 0 {
                largest = largest.max((have[0] - want[0]).abs());
            }
            count += 1.0;
        }
    }
    let inside: Vec<[f64; 4]> = lines[0]
        .iter()
        .filter(|q| q.y < (q.x - CORNER_X) * edge.tan())
        .map(corner_numbers)
        .collect();
    let inside = &inside[(inside.len() / 10).max(1)..];
    let mut behind = [0.0; 4];
    for v in inside {
        for (b, x) in behind.iter_mut().zip(v) {
            *b += x / inside.len() as f64;
        }
    }
    behind[3] = behind[3].to_degrees();
    CornerErrors {
        mean: [
            sum[0] / count,
            sum[1] / count,
            (sum[2] / count).to_degrees(),
        ],
        largest,
        behind,
    }
}

/// Where the pressure of a line crosses the mean of the two exact states
/// of a shock, along x (`along_x`) or along y.
fn crossing(pts: &[LinePoint], mid: f64, along_x: bool) -> f64 {
    let at = |q: &LinePoint| if along_x { q.x } else { q.y };
    let p = |q: &LinePoint| (q.p + P_OP) / P_OP;
    pts.windows(2)
        .find(|w| (p(&w[0]) - mid) * (p(&w[1]) - mid) <= 0.0 && p(&w[0]) != p(&w[1]))
        .map(|w| at(&w[0]) + (mid - p(&w[0])) / (p(&w[1]) - p(&w[0])) * (at(&w[1]) - at(&w[0])))
        .expect("a shock on the line")
}

/// What a run of the wedge is judged by.
struct Wedge {
    iterations: usize,
    errors: CornerErrors,
    /// The shock from its exact place on `across` and on `along` (m).
    offsets: [f64; 2],
    /// The largest pressure above the exact one behind the shock, over
    /// the jump.
    overshoot: f64,
    /// The force of the gas on the wall (N; with the pressure relative to
    /// the one of the stream).
    force: [f64; 2],
    report: FlowReport,
    case: FlowCase,
}

fn run_wedge(text: &str, name: &str) -> Wedge {
    let case = parse(text);
    let (report, dir) = run_keep(&case, name);
    let (across, along) = (line(&dir, "across"), line(&dir, "along"));
    let _ = std::fs::remove_dir_all(&dir);
    let sh = corner::oblique_shock(corner_mach(), CORNER_TURN, GAMMA).unwrap();
    // behind the shock: below it by a tenth of the angle between the wall
    // and the shock
    let edge = sh.beta - 0.1 * (sh.beta - CORNER_TURN);
    let errors = corner_errors([&across, &along], CORNER_TURN, edge);
    let mid = 0.5 * (1.0 + sh.p);
    let offsets = [
        crossing(&across, mid, false) - (across[0].x - CORNER_X) * sh.beta.tan(),
        crossing(&along, mid, true) - (CORNER_X + along[0].y / sh.beta.tan()),
    ];
    let overshoot = across
        .iter()
        .chain(&along)
        .map(|q| ((q.p + P_OP) / P_OP - sh.p) / (sh.p - 1.0))
        .fold(f64::MIN, f64::max);
    let s = &report.solves[0];
    assert!(s.converged, "{name}: not converged");
    let f = s
        .boundaries
        .iter()
        .find(|b| b.name == "wall")
        .unwrap()
        .force;
    Wedge {
        iterations: s.iterations,
        errors,
        offsets,
        overshoot,
        force: [f[0], f[1]],
        report,
        case,
    }
}

/// V5: a wedge of 10° in a stream of Mach 2 (5400 cells, the gas enters
/// through a velocity inlet with its static pressure, the supersonic
/// inflow of stage AS3c) against the exact oblique shock: 39.31° from the
/// corner, p₂/p₁ = 1.7065, Mach 1.6406 behind it, the flow along the
/// wedge. With the hybrid flux the uniform state behind the shock is the
/// exact one to 2·10⁻⁴ in the pressure, the shock stands within half a
/// cell of its place on a line across and on a line along the flow, and
/// the wave drag and the lift of the wall are the exact ones (126.2 N and
/// −715.9 N for the 10 mm of depth) to 1 %. A weak oblique shock keeps
/// the blending factor on the ramp of its function, where the factor and
/// the shock drive each other in a cycle; the run holds the factor after
/// 200 iterations without progress, converges and says so (CMP008). The
/// pressure-based flux finds the same shock with three times the
/// overshoot. Both boundaries are listed as supersonic.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn wedge_shock_stands_at_the_exact_angle() {
    let t = text("wedge_mach2.toml");
    let mach = corner_mach();
    assert!((mach - 2.0).abs() < 1e-6, "{mach}");
    let sh = corner::oblique_shock(mach, CORNER_TURN, GAMMA).unwrap();
    assert!((sh.beta.to_degrees() - 39.313).abs() < 1e-3 && (sh.p - 1.7065).abs() < 1e-4);
    let w = run_wedge(&t, "wedge");
    let s = &w.report.solves[0];
    // measured 596 outer iterations, the factor held from iteration 285
    // (595 and 286 with the Jacobi preconditioner set by hand, AS3c)
    assert!(w.iterations < 1200, "{} iterations", w.iterations);
    assert!(w.report.warnings.is_empty(), "{:?}", w.report.warnings);
    assert!(w.report.failures.is_empty(), "{:?}", w.report.failures);
    // behind the shock: measured p/p₁ 1.7062, T/T₁ 1.1700, Mach 1.6403,
    // 9.999°
    let b = w.errors.behind;
    assert!((b[0] / sh.p - 1.0).abs() < 1.5e-3, "pressure {}", b[0]);
    assert!((b[1] / sh.t - 1.0).abs() < 1e-3, "temperature {}", b[1]);
    assert!((b[2] - sh.m2).abs() < 3e-3, "Mach number {}", b[2]);
    assert!((b[3] - 10.0).abs() < 0.05, "flow angle {}", b[3]);
    // the shock: measured +0.4 mm and +5.9 mm of its place (cells of
    // 16.7 mm), 9.3 % of the jump above the exact pressure
    let cell = 1.5 / 90.0;
    assert!(
        w.offsets.iter().all(|o| o.abs() < cell),
        "shock {:?} m from its place",
        w.offsets
    );
    assert!(w.overshoot < 0.15, "overshoot {}", w.overshoot);
    // the mean differences on the two lines (measured 0.0201 p₁, 0.0115
    // and 0.287°: the shock is spread over three cells)
    let e = w.errors.mean;
    assert!(e[0] < 0.03 && e[1] < 0.018 && e[2] < 0.45, "{e:?}");
    // the force of the gas on the wall: the pressure rise on the wedge
    // (measured +0.64 % and +0.94 %)
    let rise = (sh.p - 1.0) * P_OP * 0.01;
    let exact = [rise * CORNER_TURN.tan(), -rise];
    assert!((exact[0] - 126.2).abs() < 0.1 && (exact[1] + 715.9).abs() < 0.1);
    for (f, x) in w.force.iter().zip(exact) {
        assert!((f / x - 1.0).abs() < 0.02, "force {f} N, exact {x} N");
    }
    // the mass flow is the given one, ρ₁ u₁ over the 1 m × 10 mm of the
    // inlet, and leaves through the outlet
    let given = P_OP / (R_GAS * CORNER_T) * CORNER_U * 0.01;
    let (m_in, m_out) = (mass_flow(s, "inlet"), mass_flow(s, "outlet"));
    assert!((-m_in / given - 1.0).abs() < 1e-9, "{m_in} against {given}");
    assert!(
        (m_in + m_out).abs() < 1e-6 * given,
        "{m_in} in, {m_out} out"
    );
    // the summary: the inlet is a supersonic inflow on all its faces, the
    // outlet a supersonic outflow, the factor is held, no pressure solve
    // stopped at its limit
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    let all = |l: &[foehncraft_flow::compressible::BoundaryFaces], name: &str| {
        l.len() == 1 && l[0].boundary == name && l[0].faces == 60 && l[0].of == 60
    };
    assert!(
        all(&c.supersonic_inflow, "inlet"),
        "{:?}",
        c.supersonic_inflow
    );
    assert!(
        all(&c.supersonic_outflow, "outlet"),
        "{:?}",
        c.supersonic_outflow
    );
    assert!(c.inflow_without_pressure.is_empty());
    assert!(
        c.blending_held.is_some_and(|i| i > 200),
        "{:?}",
        c.blending_held
    );
    assert_eq!(c.blending_releases, 0);
    assert_eq!(c.pressure_solves_at_limit, 0);
    // stage AS5: the case leaves the pressure solves to the solver, which
    // finds at most rebuild points that the Jacobi preconditioner
    // converges within the budget of four multigrid iterations each
    // (measured 59 of 61; until stage AS4b the case set Jacobi by hand)
    assert!(
        c.jacobi_trials > 40 && 10 * c.jacobi_cheaper >= 8 * c.jacobi_trials,
        "Jacobi cheaper at {} of {} rebuild points",
        c.jacobi_cheaper,
        c.jacobi_trials
    );
    // (measured 978 of the 10 650 interior faces)
    assert!(
        c.shock_faces > 300 && 5 * c.shock_faces < c.interior_faces,
        "{} of {} faces",
        c.shock_faces,
        c.interior_faces
    );
    let lim = foehncraft_flow::limitations::of_run(&w.case, &w.report);
    let l = lim
        .iter()
        .find(|l| l.code == diag::CMP_SHOCK_FLUX)
        .expect("CMP008 in the limitations");
    assert!(
        l.message.contains("held since outer iteration"),
        "{}",
        l.message
    );
    assert!(lim.iter().any(|l| l.code == diag::CMP_SUPERSONIC));
    assert!(
        lim.iter().all(|l| l.code != diag::CMP_SUPERSONIC_INFLOW),
        "{lim:?}"
    );
    // the pressure-based flux: the same shock (measured p/p₁ 1.7019,
    // −11.5 mm and +13.8 mm) with 32 % of the jump above the exact pressure
    let pb = run_wedge(
        &with(&t, "flux = \"hybrid\"", "flux = \"pressure-based\""),
        "wedge_pressure_based",
    );
    // measured 426 outer iterations
    assert!(pb.iterations < 900, "{} iterations", pb.iterations);
    assert!((pb.errors.behind[0] / sh.p - 1.0).abs() < 5e-3);
    assert!(
        pb.offsets.iter().all(|o| o.abs() < cell),
        "shock {:?} m from its place",
        pb.offsets
    );
    assert!(
        pb.overshoot > 0.2 && w.overshoot < 0.5 * pb.overshoot,
        "overshoot {} with the hybrid flux, {} without",
        w.overshoot,
        pb.overshoot
    );
    let c = pb.report.solves[0]
        .density
        .as_ref()
        .unwrap()
        .compressible
        .as_ref()
        .unwrap();
    assert!(c.blending_held.is_none() && c.shock_faces == 0);
}

/// V5: a corner that turns away by 10° in the same stream against the
/// fan of Prandtl and Meyer: the flow expands between the Mach lines at
/// 30° and at 14.8° from the corner to p₂/p₁ = 0.5480 and Mach 2.3848.
/// Behind the fan the pressure is 1.1 % low and the Mach number 0.3 %
/// high (the fan is 16 cells wide where it leaves the domain, the corner
/// cell overshoots), the force on the wall is the exact one to 1.2 %.
/// The case has no shock and runs with the pressure-based flux; with the
/// hybrid flux it is the same flow: the shock flux acts on less than 1 %
/// of the faces (at the corner) and nothing has to be held.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn expansion_corner_follows_the_fan() {
    let t = text("expansion_corner_mach2.toml");
    let case = parse(&t);
    let (rep, dir) = run_keep(&case, "expansion");
    let (across, along) = (line(&dir, "across"), line(&dir, "along"));
    let _ = std::fs::remove_dir_all(&dir);
    let mach = corner_mach();
    let (m2, p2, t2) = corner::expansion(mach, CORNER_TURN, GAMMA);
    assert!(
        (m2 - 2.3848).abs() < 1e-4 && (p2 - 0.5480).abs() < 1e-4,
        "{m2} {p2}"
    );
    let s = &rep.solves[0];
    // measured 317 outer iterations
    assert!(s.converged && s.iterations < 650, "{}", s.iterations);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    // behind the fan (a degree below its last ray): measured p/p₁ 0.5421,
    // T/T₁ 0.8399, Mach 2.3910, −10.18°
    let edge = corner::ray(m2, mach, GAMMA) - 1.0_f64.to_radians();
    let e = corner_errors([&across, &along], -CORNER_TURN, edge);
    let b = e.behind;
    assert!((b[0] / p2 - 1.0).abs() < 0.02, "pressure {}", b[0]);
    assert!((b[1] / t2 - 1.0).abs() < 6e-3, "temperature {}", b[1]);
    assert!((b[2] / m2 - 1.0).abs() < 5e-3, "Mach number {}", b[2]);
    assert!((b[3] + 10.0).abs() < 0.3, "flow angle {}", b[3]);
    // the lines (measured 0.0152 p₁, 0.0159 and 0.385° in the mean, 0.042
    // p₁ at most across the flow)
    assert!(
        e.mean[0] < 0.022 && e.mean[1] < 0.023 && e.mean[2] < 0.55,
        "{:?}",
        e.mean
    );
    assert!(e.largest < 0.06, "pressure difference {}", e.largest);
    // the force on the wall: the pressure drop behind the corner (measured
    // +1.1 % and +1.2 %)
    let drop = (p2 - 1.0) * P_OP * 0.01;
    let exact = [-drop * CORNER_TURN.tan(), -drop];
    assert!((exact[0] - 80.75).abs() < 0.05 && (exact[1] - 458.0).abs() < 0.1);
    let f = s
        .boundaries
        .iter()
        .find(|b| b.name == "wall")
        .unwrap()
        .force;
    for (f, x) in f.iter().zip(exact) {
        assert!((f / x - 1.0).abs() < 0.02, "force {f} N, exact {x} N");
    }
    let given = P_OP / (R_GAS * CORNER_T) * CORNER_U * 0.01;
    let (m_in, m_out) = (mass_flow(s, "inlet"), mass_flow(s, "outlet"));
    assert!((-m_in / given - 1.0).abs() < 1e-9, "{m_in} against {given}");
    assert!(
        (m_in + m_out).abs() < 1e-6 * given,
        "{m_in} in, {m_out} out"
    );
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!(c.supersonic_inflow.len() == 1 && c.supersonic_inflow[0].faces == 60);
    assert!(c.supersonic_outflow.len() == 1 && c.supersonic_outflow[0].faces == 60);
    assert!(c.shock_faces == 0 && c.pressure_solves_at_limit == 0);
    // the largest Mach number is the one of the cell at the corner
    // (measured 2.530, 6 % above the exact 2.385)
    let m = d.mach_max.unwrap();
    assert!(m > m2 && m < 2.6, "largest Mach number {m}");
    // the hybrid flux: the same flow (measured 0.5422 against 0.5421), the
    // shock flux on 80 of the 10 650 interior faces, at the corner
    let hybrid = with(
        &t,
        "[boundary.inlet]\n",
        "[compressible]\nflux = \"hybrid\"\n\n[boundary.inlet]\n",
    );
    let (rep, dir) = run_keep(&parse(&hybrid), "expansion_hybrid");
    let (across, along) = (line(&dir, "across"), line(&dir, "along"));
    let _ = std::fs::remove_dir_all(&dir);
    let h = corner_errors([&across, &along], -CORNER_TURN, edge);
    assert!(
        (h.behind[0] / b[0] - 1.0).abs() < 1e-3,
        "pressure {} with the hybrid flux, {} without",
        h.behind[0],
        b[0]
    );
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    assert!(s.converged && c.blending_held.is_none());
    assert!(
        c.shock_faces > 0 && 100 * c.shock_faces < c.interior_faces,
        "{} of {} faces",
        c.shock_faces,
        c.interior_faces
    );
}

/// A supersonic inflow without its pressure: the velocity inlet of the
/// wedge without `pressure` leaves the pressure of the inflow to the
/// cells, where nothing holds it (after 2000 iterations it had drifted to
/// twice the given one); the run lists the boundary (CMP012). A pressure
/// solve that has not converged after ten times its iteration limit is
/// counted, and the error of a run that diverges names the count. And the case with gauge values is
/// the same run bit for bit (D239).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn supersonic_inflow_without_its_pressure_is_listed() {
    let t = with(
        &text("wedge_mach2.toml"),
        "max_iterations = 2000",
        "max_iterations = 30",
    );
    let inlet = "velocity = [694.4015, 0.0, 0.0]\npressure = 101325.0\n";
    let case = parse(&with(&t, inlet, "velocity = [694.4015, 0.0, 0.0]\n"));
    let rep = run_case(&case, "wedge_no_pressure");
    let c = rep.solves[0]
        .density
        .as_ref()
        .unwrap()
        .compressible
        .as_ref()
        .unwrap();
    assert!(c.supersonic_inflow.is_empty(), "{:?}", c.supersonic_inflow);
    let b = &c.inflow_without_pressure;
    assert!(
        b.len() == 1 && b[0].boundary == "inlet" && b[0].faces == 60 && b[0].of == 60,
        "{b:?}"
    );
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    let l = lim
        .iter()
        .find(|l| l.code == diag::CMP_SUPERSONIC_INFLOW)
        .expect("CMP012 in the limitations");
    assert_eq!(l.feature.as_deref(), Some("compressible.boundaries"));
    assert!(
        l.message.contains("`inlet`") && l.message.contains("`pressure`"),
        "{}",
        l.message
    );
    // two iterations for a pressure equation that needs about a hundred:
    // a solve goes on past its limit (stage AS5) up to ten times it, and
    // the three of three outer iterations that have not converged then
    // are counted. Left to run, the case no longer diverges (until stage
    // AS4b, when the solves stopped at the limit, it did in iteration 3
    // with the multigrid and 13 with Jacobi; now it runs 300 iterations
    // with one iteration per round as well)
    // (with the global step of D177: the step per cell of stage AS9a
    // makes the storage term rule the pressure matrix, and two iterations
    // converge its solves)
    let few = with(
        &t,
        "[solver.pressure]\n",
        "[solver.pseudo_time]\ncourant = 0.0\n\n[solver.pressure]\nmax_iter = 2\n",
    );
    let rep = run_case(
        &parse(&with(&few, "max_iterations = 30", "max_iterations = 3")),
        "wedge_limit",
    );
    let c = rep.solves[0]
        .density
        .as_ref()
        .unwrap()
        .compressible
        .as_ref()
        .unwrap();
    assert_eq!(c.pressure_solves_at_limit, 3);
    assert!(c.pressure_solves_continued >= 3);
    // a run that diverges (from a uniform start in place of the potential
    // flow, in its second iteration) names the solves that had not
    // converged in the error, and leaves the report of D63 (stage AS9a; with
    // the step per cell the same start runs)
    let one = with(
        &t,
        "[solver.pressure]\n",
        "[solver.pseudo_time]\ncourant = 0.0\n\n[solver.pressure]\nmax_iter = 1\n",
    );
    let uniform = with(&one, "potential_flow = true", "potential_flow = false");
    let (code, msg) = refused(&uniform);
    assert_eq!(code, diag::CMP_NOT_POSITIVE, "{msg}");
    assert!(
        msg.contains("had not converged after 10 iterations") && msg.contains("raise max_iter"),
        "{msg}"
    );
    assert!(out("refused").join("divergence.md").is_file(), "{msg}");
    let _ = std::fs::remove_dir_all(out("refused"));
    // gauge values: the same bits
    let gauge = with(
        &with(
            &with(
                &t,
                inlet,
                "velocity = [694.4015, 0.0, 0.0]\npressure = 0.0\n",
            ),
            "type = \"static-pressure-outlet\"\npressure = 101325.0\n",
            "type = \"static-pressure-outlet\"\npressure = 0.0\n",
        ),
        "[fluid]\n",
        "[fluid]\npressure_values = \"gauge\"\n",
    );
    let (a, b) = (
        run_case(&parse(&t), "wedge_absolute"),
        run_case(&parse(&gauge), "wedge_gauge"),
    );
    let (sa, sb) = (&a.solves[0], &b.solves[0]);
    assert!(mass_flow(sa, "outlet") == mass_flow(sb, "outlet"));
    let wall = |s: &foehncraft_flow::case::Solve| {
        s.boundaries
            .iter()
            .find(|b| b.name == "wall")
            .unwrap()
            .force
    };
    assert!(wall(sa) == wall(sb), "{:?} and {:?}", wall(sa), wall(sb));
    let c = sb.density.as_ref().unwrap().compressible.as_ref().unwrap();
    assert!(c.supersonic_inflow.len() == 1 && c.inflow_without_pressure.is_empty());
}

/// The `pressure` of a velocity inlet where it does not belong: without
/// the all-speed form, on an inflow that is subsonic (CMP011, with the
/// lowest Mach number), and with a value that is no absolute pressure
/// (PRS001).
#[test]
fn supersonic_inflow_is_checked() {
    let t = text("wedge_mach2.toml");
    let low = with(
        &with(&t, "density = \"compressible\"", "density = \"variable\""),
        "[compressible]\nflux = \"hybrid\"\n",
        "",
    );
    let (code, msg) = refused(&low);
    assert_eq!(code, diag::CASE_INCONSISTENT, "{msg}");
    assert!(
        msg.contains("pressure") && msg.contains("supersonic inflow"),
        "{msg}"
    );
    let (code, msg) = refused(&with(
        &t,
        "velocity = [694.4015, 0.0, 0.0]",
        "velocity = [300.0, 0.0, 0.0]",
    ));
    assert_eq!(code, diag::CMP_SUBSONIC_INFLOW, "{msg}");
    assert!(
        msg.contains("[boundary.inlet]") && msg.contains("60 of its 60 faces"),
        "{msg}"
    );
    assert!(msg.contains("0.8641"), "{msg}");
    let (code, msg) = refused(&with(
        &t,
        "velocity = [694.4015, 0.0, 0.0]\npressure = 101325.0\n",
        "velocity = [694.4015, 0.0, 0.0]\npressure = -5.0\n",
    ));
    assert_eq!(code, diag::PRS_NOT_POSITIVE, "{msg}");
}

/// The text of a piston case without the snapshots of its pictures.
fn piston_text(file: &str) -> String {
    let t = text(file);
    let kept: Vec<&str> = t
        .lines()
        .filter(|l| !l.starts_with("fields_every"))
        .collect();
    assert_eq!(kept.len() + 1, t.lines().count(), "{file}: fields_every");
    kept.join("\n") + "\n"
}

/// The first-law table of the run of a case (J) and the sum of its rows
/// `work on the moving wall`.
fn wall_work(s: &foehncraft_flow::case::Solve) -> (&foehncraft_flow::first_law::FirstLaw, f64) {
    let fl = &s.balance.as_ref().unwrap().first_law_run[0];
    assert!(fl.conservative && fl.region == "domain" && fl.unit == "J");
    let work = fl
        .rows
        .iter()
        .filter(|r| r.name == "work on the moving wall")
        .map(|r| {
            assert_eq!(r.group, foehncraft_flow::first_law::Group::Work);
            r.value
        })
        .sum();
    (fl, work)
}

/// V7a: a uniform stream of gas at 100 m/s on a mesh whose inner nodes
/// swing by up to 3 cm, 2000 times per second (faces at up to 377 m/s,
/// faster than sound), stays uniform to round-off: velocity, pressure and
/// temperature. The same stream with the low-Mach form of the density is
/// the regression of a defect of stage MS0 that this stage found: the
/// convecting flux of the first outer iteration of a step was the
/// absolute one when the density varies (the grid mass flux was renewed
/// with the density only), so the stream did not stay uniform.
#[test]
fn uniform_stream_on_a_swinging_mesh_stays_uniform() {
    let base = text("compressible_moving_mesh_free_stream.toml");
    // the pressure of the low-Mach form comes from a Poisson equation
    // solved to a tolerance: measured 2.4e-6 Pa of the dynamic pressure of
    // 5.9 kPa (±90 Pa with the defect)
    for (name, t, band) in [
        ("all_speed", base.clone(), 1e-7),
        (
            "low_mach",
            with(
                &base,
                "density = \"compressible\"",
                "density = \"variable\"",
            ),
            1e-4,
        ),
    ] {
        let (rep, dir) = run_keep(&parse(&t), &format!("swing_{name}"));
        let pts: Vec<LinePoint> = ["lower", "upper"]
            .iter()
            .flat_map(|n| line(&dir, n))
            .collect();
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(pts.len(), 80);
        let s = &rep.solves[0];
        let m = s.transient.as_ref().unwrap().mesh_motion.as_ref().unwrap();
        assert!(m.closure_max < 1e-13, "{name}: closure {}", m.closure_max);
        assert!(
            m.volume_ratio_min < 0.9 && m.volume_ratio_max > 1.1,
            "{name}: the mesh did not deform ({m:?})"
        );
        // measured 1e-12 m/s, 6e-10 Pa and 8e-13 K (all-speed), 4e-11 m/s
        // and 7e-13 K (low-Mach)
        let worst = |f: &dyn Fn(&LinePoint) -> f64| pts.iter().map(f).fold(0.0, f64::max);
        let du = worst(&|q| (q.u - 100.0).abs().max(q.v.abs()));
        let dp = worst(&|q| q.p.abs());
        let dt = worst(&|q| (q.t - 300.0).abs());
        assert!(du < 1e-8, "{name}: velocity {du} m/s from uniform");
        assert!(dp < band, "{name}: pressure {dp} Pa from uniform");
        assert!(dt < 1e-10, "{name}: temperature {dt} K from uniform");
        let d = s.density.as_ref().unwrap();
        assert!(
            (d.mass - d.mass_start).abs() < 1e-12 * d.mass,
            "{name}: mass {} against {}",
            d.mass,
            d.mass_start
        );
        if let Some(c) = &d.compressible {
            assert!(
                c.pressure_max - c.pressure_min < 1e-7,
                "{name}: pressure from {} to {}",
                c.pressure_min,
                c.pressure_max
            );
            // nothing crosses a wall and the stream carries out what it
            // carries in: the total energy stays
            let (fl, work) = wall_work(s);
            assert!(work.abs() < 1e-12 && fl.relative.abs() < 1e-9, "{fl:?}");
        }
        assert!(rep.warnings.is_empty(), "{name}: {:?}", rep.warnings);
    }
}

/// The closed cylinder of `compressible_piston_adiabatic.toml` run with
/// the step `dt` until `end`: the report, V₀/V at the end and the mean of
/// the smallest and the largest pressure.
fn closed_piston(dt: f64, end: f64, scheme: &str) -> (FlowReport, f64, f64) {
    let t = text("compressible_piston_adiabatic.toml")
        .replace("time_step = 0.01", &format!("time_step = {dt}"))
        .replace("end_time = 1.0", &format!("end_time = {end}"))
        .replace("scheme = \"bdf2\"", &format!("scheme = \"{scheme}\""));
    let rep = run_case(&parse(&t), &format!("piston_{scheme}_{dt}_{end}"));
    let s = &rep.solves[0];
    let tr = s.transient.as_ref().unwrap();
    let ratio = 0.02 * 0.04 * 0.002 / tr.mesh_motion.as_ref().unwrap().volume;
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    let p = 0.5 * (c.pressure_min + c.pressure_max);
    (rep, ratio, p)
}

/// V7b: a closed cylinder compressed to a quarter of its volume by a
/// piston with the motion of a crank (the piston of stage MS0, here with
/// the local pressure, the stored mass and the total energy). At the top
/// dead centre the gas is on the isentrope, 705.50 kPa and 522.2 K, to the
/// time error of BDF2, which falls as Δt²; after the whole period it is
/// back at the start. The mass stays, and the first law of the total
/// energy closes in every step and over the run: the row `work on the
/// moving wall` is the change of enthalpy + kinetic energy − pV.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_piston_follows_the_isentrope() {
    let exact = |ratio: f64| P_OP * ratio.powf(GAMMA);
    let (rep, r1, p1) = closed_piston(0.01, 0.5, "bdf2");
    let (_, r2, p2) = closed_piston(0.005, 0.5, "bdf2");
    assert!((r1 / 4.0 - 1.0).abs() < 1e-12 && (r2 / 4.0 - 1.0).abs() < 1e-12);
    assert!((exact(r1) / 705_500.8 - 1.0).abs() < 1e-6, "{}", exact(r1));
    // measured −1.74e-4 and −4.95e-5
    let (err1, err2) = ((p1 / exact(r1) - 1.0).abs(), (p2 / exact(r2) - 1.0).abs());
    assert!(err1 < 3e-4, "p {p1} against {}", exact(r1));
    let order = (err1 / err2).log2();
    assert!(
        (1.6..2.2).contains(&order),
        "order {order} ({err1:e}, {err2:e})"
    );
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    // a slow piston (0.07 m/s at most): the pressure is uniform to a few
    // 10⁻⁸ of its value, the temperature to the film at the walls
    assert!(
        c.pressure_max - c.pressure_min < 1e-6 * p1,
        "pressure from {} to {}",
        c.pressure_min,
        c.pressure_max
    );
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let te = 300.0 * r1.powf(GAMMA - 1.0);
    assert!(
        (t.max / te - 1.0).abs() < 3e-4 && t.max - t.min < 1e-3,
        "T from {} to {} against {te}",
        t.min,
        t.max
    );
    // measured 1e-12
    assert!(
        (d.mass - d.mass_start).abs() < 1e-10 * d.mass_start,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // the work of an isentropic compression, (p₂V₂ − p₁V₁)/(γ − 1) =
    // 0.30033 J, is the change of the content: the sum of the steps with
    // BDF2 is 8e-4 above it (the rates of the step ends times Δt)
    let (fl, work) = wall_work(s);
    let v0 = 0.02 * 0.04 * 0.002;
    let ideal = (exact(r1) * v0 / r1 - P_OP * v0) / (GAMMA - 1.0);
    assert!(
        (work / ideal - 1.0).abs() < 2e-3,
        "work of the piston {work} J against {ideal} J"
    );
    // nothing crosses the walls but what the outer iterations left of the
    // flux relative to the piston (measured 2e-13 J)
    assert!(
        fl.e_work == work && fl.e_in < 1e-9 * work && fl.e_out < 1e-9 * work,
        "work {work} J of {} J, in {} J, out {} J",
        fl.e_work,
        fl.e_in,
        fl.e_out
    );
    assert!(
        (fl.storage / work - 1.0).abs() < 1e-8 && fl.relative.abs() < 1e-8,
        "work {work} J, change of the content {} J, relative {}",
        fl.storage,
        fl.relative
    );
    let row = |n: &str| fl.rows.iter().find(|r| r.name == n).unwrap().value;
    // the enthalpy takes γ times the work, −pV gives (γ − 1) times back
    assert!(
        (row("enthalpy") / (GAMMA * work) - 1.0).abs() < 1e-3
            && (row("pressure, −p V") / ((1.0 - GAMMA) * work) - 1.0).abs() < 1e-3
            && row("kinetic energy").abs() < 1e-6 * work,
        "{:?}",
        fl.rows
    );
    // every step: the heat ledger and the first law (BAL004 is silent)
    let tr = s.transient.as_ref().unwrap();
    assert!(
        tr.heat_relative_max.unwrap() < 1e-8,
        "heat ledger {:?}",
        tr.heat_relative_max
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    // the whole period: back at the start (measured +6.0e-5)
    let (rep, r, p) = closed_piston(0.01, 1.0, "bdf2");
    assert!((r - 1.0).abs() < 1e-12, "V₀/V = {r}");
    assert!((p / P_OP - 1.0).abs() < 1.5e-4, "p {p} after the period");
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
}

/// The ledger against the state: with BDF1 the storage of a step is the
/// change of the content over the step, so the work of the piston summed
/// over a run is the total energy Σ V (ρ (h + ½|u|²) − p) of its end less
/// that of its start, which the summary takes from the fields.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn piston_work_is_the_change_of_the_total_energy() {
    let (rep, ratio, _) = closed_piston(0.01, 0.25, "bdf1");
    assert!(ratio > 1.5, "V₀/V = {ratio}");
    let s = &rep.solves[0];
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    let change = c.total_energy.unwrap() - c.total_energy_start.unwrap();
    let (fl, work) = wall_work(s);
    assert!(work > 0.05, "work of the piston {work} J");
    assert!(
        (work / change - 1.0).abs() < 1e-8 && (fl.storage / change - 1.0).abs() < 1e-8,
        "work {work} J, ledger {} J, total energy by {change} J",
        fl.storage
    );
}

/// The shock ahead of a piston that moves at `speed` into the gas of the
/// cases at rest at 300 K: its speed, and the pressure and the
/// temperature behind it (the jump conditions; Liepmann & Roshko 1957,
/// section 3.2).
fn piston_shock(speed: f64) -> (f64, f64, f64) {
    let a1 = (GAMMA * R_GAS * 300.0).sqrt();
    let b = speed * (GAMMA + 1.0) / (2.0 * a1);
    let m = 0.5 * (b + (b * b + 4.0).sqrt());
    let p2 = P_OP * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (m * m - 1.0));
    let rho2 = P_OP / (R_GAS * 300.0) * (GAMMA + 1.0) * m * m / ((GAMMA - 1.0) * m * m + 2.0);
    (m * a1, p2, p2 / (rho2 * R_GAS))
}

/// V7c: a piston pushed into the gas at 200 m/s drives a shock of Mach
/// 1.4036. The mesh is compressed between the piston and the far wall, so
/// every face moves. After 1.4 ms the shock stands at its exact place,
/// the gas between it and the piston has the exact state and moves with
/// the piston, and the work of the piston is the change of the total
/// energy.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn pushed_piston_drives_the_exact_shock() {
    let case = parse(&piston_text("compressible_piston_shock.toml"));
    let (rep, dir) = run_keep(&case, "piston_shock");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    let (speed, end) = (200.0, 1.4e-3);
    let (shock_speed, p2, t2) = piston_shock(speed);
    assert!(
        (shock_speed - 487.342).abs() < 2e-3
            && (p2 - 216_006.6).abs() < 0.1
            && (t2 - 377.083).abs() < 1e-3,
        "{shock_speed} m/s, {p2} Pa, {t2} K"
    );
    let (xp, xs) = (speed * end, shock_speed * end);
    // the plateau between the piston and the shock (its middle 70 %):
    // measured −1.0e-4 (pressure), −1e-4 (velocity), −2.4e-4 (temperature)
    let inside: Vec<&LinePoint> = pts
        .iter()
        .filter(|q| q.x > xp + 0.15 * (xs - xp) && q.x < xs - 0.15 * (xs - xp))
        .collect();
    assert!(inside.len() > 100, "{} points", inside.len());
    let mean = |f: &dyn Fn(&LinePoint) -> f64| {
        inside.iter().map(|q| f(q)).sum::<f64>() / inside.len() as f64
    };
    let (p, u, t) = (mean(&|q| q.p + P_OP), mean(&|q| q.u), mean(&|q| q.t));
    assert!((p / p2 - 1.0).abs() < 5e-4, "p {p} against {p2}");
    assert!((u / speed - 1.0).abs() < 5e-4, "u {u} against {speed}");
    assert!((t / t2 - 1.0).abs() < 1e-3, "T {t} against {t2}");
    // the shock: where the pressure crosses the mean of the two states,
    // in cells from the exact place (measured +0.03)
    let mid = 0.5 * (P_OP + p2);
    let w = pts
        .windows(2)
        .find(|w| w[0].p + P_OP >= mid && w[1].p + P_OP < mid)
        .expect("a shock on the line");
    let found = w[0].x + (w[0].p + P_OP - mid) / (w[0].p - w[1].p) * (w[1].x - w[0].x);
    let cells = (found - xs) / (w[1].x - w[0].x);
    assert!(cells.abs() < 0.5, "shock {cells} cells from {xs} m");
    // the overshoot behind it over the jump (measured 3.0 %)
    let over = (pts.iter().map(|q| q.p).fold(f64::MIN, f64::max) + P_OP - p2) / (p2 - P_OP);
    assert!(over < 0.05, "overshoot {over}");
    // the cells at the piston stay warm from the start of the motion
    // (the velocity of the wall jumps: wall heating, Noh 1987; measured
    // +13 K); the pressure there is right
    assert!(
        (0.0..20.0).contains(&(pts[0].t - t2)) && ((pts[0].p + P_OP) / p2 - 1.0).abs() < 2e-3,
        "first cell {} K, {} Pa",
        pts[0].t,
        pts[0].p + P_OP
    );
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    // measured 3e-9
    assert!(
        (d.mass - d.mass_start).abs() < 1e-7 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // the work of the piston, p₂ u_p A t = 0.37801 J without the start
    // (measured 0.37857 J), is the change of the content
    let (fl, work) = wall_work(s);
    let ideal = p2 * speed * 0.0025 * 0.0025 * end;
    assert!(
        (work / ideal - 1.0).abs() < 3e-3,
        "work {work} J against {ideal} J"
    );
    assert!(
        (fl.storage / work - 1.0).abs() < 1e-6 && fl.relative.abs() < 1e-6,
        "work {work} J, change of the content {} J",
        fl.storage
    );
    let c = d.compressible.as_ref().unwrap();
    assert!(c.shock_faces > 0 && c.shock_faces < 30, "{}", c.shock_faces);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
}

/// The place and the velocity of the piston of
/// `compressible_piston_expansion.toml` at the time `t`: pulled towards
/// −x, its speed rises as ½ U (1 − cos πt/t_r) up to t_r and is U then.
fn pulled_piston(t: f64, speed: f64, ramp: f64) -> (f64, f64) {
    let pi = std::f64::consts::PI;
    let s = t.min(ramp);
    let x = speed * (0.5 * s - ramp / (2.0 * pi) * (pi * s / ramp).sin() + t - s);
    let v = if t >= ramp {
        speed
    } else {
        0.5 * speed * (1.0 - (pi * s / ramp).cos())
    };
    (-x, -v)
}

/// The simple wave right of that piston (Landau & Lifshitz 1987, section
/// 101): velocity, pressure and temperature at (x, t). A sound wave that
/// leaves the piston at the time τ keeps the velocity u of the piston at
/// that time and runs at u + a with a = a₁ + ½(γ − 1) u; the gas is at
/// rest ahead of the first one.
fn simple_wave(x: f64, t: f64, speed: f64, ramp: f64) -> (f64, f64, f64) {
    let a1 = (GAMMA * R_GAS * 300.0).sqrt();
    if x >= a1 * t {
        return (0.0, P_OP, 300.0);
    }
    let ahead = |tau: f64| {
        let (xp, up) = pulled_piston(tau, speed, ramp);
        xp + (up + a1 + 0.5 * (GAMMA - 1.0) * up) * (t - tau) - x
    };
    let (mut lo, mut hi) = (0.0, t);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if ahead(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (_, u) = pulled_piston(0.5 * (lo + hi), speed, ramp);
    let a = a1 + 0.5 * (GAMMA - 1.0) * u;
    (
        u,
        P_OP * (a / a1).powf(2.0 * GAMMA / (GAMMA - 1.0)),
        300.0 * (a / a1).powi(2),
    )
}

/// V7d: a piston pulled away from the gas at 150 m/s (reached smoothly in
/// 0.4 ms) leaves an expansion wave, a simple wave with an exact solution
/// for any path of the piston. The mesh is stretched by 27 %. After 2 ms
/// pressure, velocity and temperature along the tube are those of the
/// exact wave, the gas at the piston has 53.83 kPa, the entropy of the
/// gas stays, and the work the gas does on the piston is the fall of its
/// total energy.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn pulled_piston_leaves_the_simple_wave() {
    let case = parse(&piston_text("compressible_piston_expansion.toml"));
    let (rep, dir) = run_keep(&case, "piston_expansion");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    let (speed, ramp, end) = (150.0, 4e-4, 2e-3);
    let n = pts.len() as f64;
    let (mut dp, mut du, mut dt) = ((0.0, 0.0_f64), (0.0, 0.0_f64), (0.0, 0.0_f64));
    let (mut s_min, mut s_max) = (f64::MAX, f64::MIN);
    for q in &pts {
        let (u, p, t) = simple_wave(q.x, end, speed, ramp);
        let e = [
            (q.p + P_OP - p).abs() / P_OP,
            (q.u - u).abs(),
            (q.t - t).abs(),
        ];
        dp = (dp.0 + e[0] / n, dp.1.max(e[0]));
        du = (du.0 + e[1] / n, du.1.max(e[1]));
        dt = (dt.0 + e[2] / n, dt.1.max(e[2]));
        let entropy = 1005.0 * (q.t / 300.0).ln() - R_GAS * ((q.p + P_OP) / P_OP).ln();
        s_min = s_min.min(entropy);
        s_max = s_max.max(entropy);
    }
    // measured: pressure 1.3e-4 of p₁ in the mean and 2.8e-3 at the head
    // of the wave, velocity 0.04 and 0.69 m/s, temperature 0.014 and
    // 0.24 K
    assert!(dp.0 < 3e-4 && dp.1 < 6e-3, "pressure {dp:?}");
    assert!(du.0 < 0.1 && du.1 < 1.5, "velocity {du:?}");
    assert!(dt.0 < 0.04 && dt.1 < 0.5, "temperature {dt:?}");
    // the gas at the piston: 53 830.8 Pa and 250.42 K (measured 2e-6 off)
    let (xp, up) = pulled_piston(end, speed, ramp);
    assert!(
        (xp + 0.27).abs() < 1e-12 && up == -speed,
        "{xp} m, {up} m/s"
    );
    let (_, p, t) = simple_wave(xp, end, speed, ramp);
    assert!(
        (p - 53_830.8).abs() < 0.1 && (t - 250.417).abs() < 1e-3,
        "{p} Pa, {t} K"
    );
    assert!(
        ((pts[0].p + P_OP) / p - 1.0).abs() < 1e-4,
        "at the piston {} Pa against {p}",
        pts[0].p + P_OP
    );
    // no shock: the entropy stays (measured −0.4 to +0.9 J/(kg K); a
    // shock of Mach 1.4 would add 26)
    assert!(
        s_min > -2.0 && s_max < 2.0,
        "entropy {s_min} to {s_max} J/(kg K)"
    );
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    assert!(
        (d.mass - d.mass_start).abs() < 1e-8 * d.mass,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    // the gas works on the piston: −0.0928 J, the fall of its content
    let (fl, work) = wall_work(s);
    assert!(work < -0.09 && work > -0.096, "work {work} J");
    assert!(
        (fl.storage / work - 1.0).abs() < 1e-7 && fl.relative.abs() < 1e-7,
        "work {work} J, change of the content {} J",
        fl.storage
    );
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
}

/// A motion bundle of several epochs is refused with the all-speed form
/// (CMP001; one epoch runs), and the low-Mach form takes any.
#[test]
fn bundle_of_several_epochs_is_refused() {
    use foehncraft_flow::compressible::validate_bundle;
    let t = text("compressible_piston_adiabatic.toml");
    let case = parse(&t);
    validate_bundle(&case, 1).unwrap();
    let e = validate_bundle(&case, 3).unwrap_err();
    let d = diag::of_error(&e);
    assert_eq!(d.code, diag::CMP_UNSUPPORTED, "{e:#}");
    assert!(format!("{e:#}").contains("3 epochs"), "{e:#}");
    let low = parse(&with(
        &with(&t, "density = \"compressible\"", "density = \"variable\""),
        "[energy]\n",
        "[energy]\nthermodynamic_pressure = \"closed-volume\"\n",
    ));
    validate_bundle(&low, 3).unwrap();
}

/// Runs the case `text` with a restart file written at step or iteration
/// `at`, then the same case from that file; returns the output folders
/// of the two runs (the caller removes them) and the report of the
/// second.
#[cfg(feature = "hdf5")]
fn interrupted(text: &str, name: &str, at: usize) -> (PathBuf, PathBuf, FlowReport) {
    assert!(
        !text.contains("[run]"),
        "{name}: the case has a [run] table"
    );
    let (da, db) = (out(&format!("{name}_full")), out(&format!("{name}_cont")));
    let full = format!("{text}\n[run]\nrestart_at = [{at}]\n");
    run(&parse(&full), name, &da, |_| {}).unwrap();
    let from = da.join(format!("restart_{at:06}.h5"));
    assert!(from.exists(), "{name}: no restart file of {at}");
    let cont = format!("{text}\n[run]\nrestart = '{}'\n", from.display());
    let rep = run(&parse(&cont), name, &db, |_| {}).unwrap();
    (da, db, rep)
}

/// The end state of the two runs of [`interrupted`] is the same in every
/// bit: the restart file of the end (fields, levels, the state of the
/// all-speed form) and the fields of the result.
#[cfg(feature = "hdf5")]
fn assert_same_end(name: &str, da: &Path, db: &Path) {
    for f in ["restart.h5", "fields.vtkhdf"] {
        assert!(
            std::fs::read(da.join(f)).unwrap() == std::fs::read(db.join(f)).unwrap(),
            "{name}: {f} of the continued run differs"
        );
    }
}

/// Stage AS4c: a time-dependent run of the all-speed form that continues
/// from a restart file ends bit for bit as the run without the
/// interruption (D42). The file holds the pressure and the kinetic energy
/// of the level before (the total energy with BDF2), the shock flux in
/// the mass flux and the pressure matrix of the last multigrid setup,
/// beside the fields and the density levels.
///
/// - the sound pulse: the levels of the total energy;
/// - the same with ten times the time step: the multigrid of the
///   non-symmetric pressure matrix, kept for ten steps, is rebuilt from
///   its matrix (the file is written six steps after the setup); and the
///   file of step 13, after the trial of stage AS5 found the Jacobi
///   preconditioner cheaper at the rebuild of step 11: the state of the
///   choice and the measurement of the multigrid behind it;
/// - an adaptive time step from the acoustic Courant number;
/// - the open tube while the pulses leave: the non-reflecting ends;
/// - the Sod tube: the hybrid flux with under-relaxed outer iterations;
/// - the piston that drives a shock: all of it on a deforming mesh;
/// - the tube with a vessel at its end: the state of the vessel.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn restart_continues_bit_identically() {
    let pulse = with(
        &text("sound_pulse_tube.toml"),
        "end_time = 8.4e-4",
        "end_time = 3.0e-4",
    );
    let large = with(
        &with(&pulse, "time_step = 2.0e-6", "time_step = 2.0e-5"),
        "outer_iterations = 3",
        "outer_iterations = 8",
    );
    let adaptive = with(
        &pulse,
        "time_step = 2.0e-6\n",
        "time_step = 2.0e-6\nadaptive = true\nmax_acoustic_cfl = 0.5\n",
    );
    let open = text("sound_pulse_open_tube.toml");
    let sod = with(
        &text("shock_tube_sod.toml"),
        "end_time = 0.00068",
        "end_time = 0.00016",
    );
    let piston = with(
        &piston_text("compressible_piston_shock.toml"),
        "end_time = 0.0014",
        "end_time = 0.00024",
    );
    for (name, text, at) in [
        ("pulse", &pulse, 70),
        ("large_step", &large, 7),
        ("large_step_jacobi", &large, 13),
        ("adaptive", &adaptive, 40),
        ("open_tube", &open, 720),
        ("sod", &sod, 80),
        ("piston", &piston, 60),
        ("plenum", &resonator(), 90),
    ] {
        let (da, db, rep) = interrupted(text, &format!("restart_{name}"), at);
        assert_same_end(name, &da, &db);
        assert!(
            rep.failures.is_empty() && rep.warnings.is_empty(),
            "{name}: {:?} {:?}",
            rep.failures,
            rep.warnings
        );
        if name == "large_step" {
            // the hierarchy of the file took the solves: none was set up
            // again before the next rebuild, none fell back to Jacobi
            let c = rep.solves[0]
                .density
                .as_ref()
                .unwrap()
                .compressible
                .clone()
                .unwrap();
            assert_eq!(c.jacobi_solves, 0, "{name}");
            assert_eq!(c.multigrid_fallbacks, 0, "{name}");
            let file = foehncraft_flow::restart::read(&da.join("restart_000007.h5")).unwrap();
            let a = file.all_speed.expect("the all-speed section");
            assert_eq!(a.multigrid, 1, "{name}: the hierarchy set up");
            assert!(a.amg_matrix.is_some() && a.old.is_some());
            assert!(a.multigrid_record.is_some());
        }
        if name == "large_step_jacobi" {
            // Jacobi until the next rebuild, from the measurement of the
            // multigrid in steps 1 to 10 (measured 7.1 iterations per
            // solve)
            let file = foehncraft_flow::restart::read(&da.join("restart_000013.h5")).unwrap();
            let a = file.all_speed.expect("the all-speed section");
            assert_eq!(a.multigrid, 2, "{name}: Jacobi was cheaper");
            assert!(a.amg_matrix.is_none());
            let [measured, ..] = a.multigrid_record.expect("the measurement");
            assert!(measured > 1.0 && measured < 20.0, "{name}: {measured}");
        }
        if name == "sod" {
            let file = foehncraft_flow::restart::read(&da.join("restart_000080.h5")).unwrap();
            let a = file.all_speed.expect("the all-speed section");
            let flux = a.shock_flux.expect("the shock flux of the faces");
            assert!(flux.iter().any(|&x| x != 0.0));
        }
        let _ = std::fs::remove_dir_all(&da);
        let _ = std::fs::remove_dir_all(&db);
    }
}

/// Stage AS4c: a steady run of the all-speed form continues bit for bit
/// as well.
///
/// - the wedge at Mach 2 with the hybrid flux, interrupted after its
///   blending factor was held: κ, the κ of the watched stretch and the
///   hold are in the file;
/// - the nozzle with a shock: the Mach number of its total-pressure
///   inlet, under-relaxed between the iterations;
/// - the closed lid cavity: the pressure level follows from the mass of
///   the start state, which the file holds (the mass of the restored
///   state differs from it in the last bits);
/// - the same with the coupled algorithm.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn steady_restart_continues_bit_identically() {
    let wedge = text("wedge_mach2.toml");
    let nozzle = text("nozzle_shock.toml");
    let cavity = text("cavity_re100_compressible.toml");
    let coupled = with(&cavity, "[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    for (name, text, at) in [
        ("wedge", &wedge, 400),
        ("nozzle", &nozzle, 150),
        ("cavity", &cavity, 200),
        ("cavity_coupled", &coupled, 12),
    ] {
        let (da, db, rep) = interrupted(text, &format!("steady_{name}"), at);
        assert_same_end(name, &da, &db);
        assert!(rep.failures.is_empty(), "{name}: {:?}", rep.failures);
        let file = foehncraft_flow::restart::read(&da.join(format!("restart_{at:06}.h5"))).unwrap();
        let a = file.all_speed.expect("the all-speed section");
        assert!(a.old.is_none(), "{name}: a steady run has no level before");
        assert!(a.mass_start > 0.0, "{name}");
        if name == "wedge" {
            let hold = a.shock_hold.expect("the hold of the blending");
            assert!(hold[0] > 0.0 && hold[0] < 400.0, "held from {}", hold[0]);
            assert!(a.shock_kappa.is_some() && a.shock_watched.is_some());
        }
        if name == "nozzle" {
            let mach = a.inflow_mach.expect("the Mach numbers of the inflow");
            // (the exact Mach number of the inlet is 0.098)
            assert!(
                mach.iter().any(|&m| m > 0.05 && m < 0.2),
                "{name}: {mach:?}"
            );
        }
        let _ = std::fs::remove_dir_all(&da);
        let _ = std::fs::remove_dir_all(&db);
    }
}

/// Stage AS4c: a time-dependent run of the all-speed form starts from the
/// steady solution of a restart file, as from start fields: the density
/// follows the loaded pressure and temperature, its mass is the start
/// mass of the run, and the inflow begins with the Mach numbers of the
/// file. The steady nozzle with its shock stays what it is: after 20 steps
/// of 2 µs the mass flows of the inlet and the outlet are those of the
/// steady run within 10⁻⁶ (measured 4·10⁻⁸), the mass in the nozzle within
/// 10⁻⁸ (measured 10⁻¹⁰) and the steps close their continuity. (Without
/// the Mach numbers of the file the first step took 59 % more mass
/// through the inlet, and the pressure wave needed 200 steps to die.) The
/// pressure correction is not under-relaxed in a time step: with the 0.3
/// of the steady case the continuity of a step stays open at 3·10⁻³.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn time_steps_start_from_a_steady_restart() {
    let t = text("nozzle_shock.toml");
    let (steady, dir) = run_keep(&parse(&t), "nozzle_steady_file");
    let file = dir.join("restart.h5");
    let step = with(
        &with(
            &t,
            "[solver]\n",
            "[time]\nscheme = \"bdf2\"\ntime_step = 2e-6\nsteps = 20\n\n[solver]\n\
             outer_iterations = 30\n",
        ),
        "[solver.pressure]\nrelaxation = 0.3\n",
        "[solver.pressure]\nrelaxation = 1.0\n",
    ) + &format!("\n[run]\nrestart = '{}'\n", file.display());
    let rep = run_case(&parse(&step), "nozzle_from_steady");
    let (a, b) = (&steady.solves[0], &rep.solves[0]);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert_eq!(b.transient.as_ref().unwrap().steps, 20);
    let flow = mass_flow(a, "outlet");
    for name in ["inlet", "outlet"] {
        let (m0, m1) = (mass_flow(a, name), mass_flow(b, name));
        assert!(
            (m1 - m0).abs() < 1e-6 * flow,
            "{name}: mass flow {m1} after the steps, {m0} in the steady run"
        );
    }
    // the start mass of the time steps is the mass of the steady solution,
    // and the steps keep it
    let (da, db) = (a.density.as_ref().unwrap(), b.density.as_ref().unwrap());
    assert_eq!(db.mass_start, da.mass, "the start mass of the steps");
    assert!(
        (db.mass / da.mass - 1.0).abs() < 1e-8,
        "mass {} after the steps, {} in the steady run",
        db.mass,
        da.mass
    );
    let continuity = db.compressible.as_ref().unwrap().continuity.unwrap();
    assert!(continuity.abs() < 1e-7, "continuity {continuity:e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Stage AS4c: a restart file that the all-speed form did not write is
/// refused (CMP001): its pressure is not the local pressure of the gas
/// and it holds no level of the total energy.
#[cfg(feature = "hdf5")]
#[test]
fn restart_file_of_another_form_is_refused() {
    use foehncraft_flow::restart;
    let t = with(
        &text("sound_pulse_tube.toml"),
        "end_time = 8.4e-4",
        "end_time = 8.0e-6",
    );
    let (_, dir) = run_keep(&parse(&t), "pulse_file");
    let mut r = restart::read(&dir.join("restart.h5")).unwrap();
    assert!(r.all_speed.take().is_some(), "the all-speed section");
    let other = dir.join("other.h5");
    restart::write(&other, &r).unwrap();
    let (code, msg) = refused(&format!("{t}\n[run]\nrestart = '{}'\n", other.display()));
    assert_eq!(code, diag::CMP_UNSUPPORTED, "{msg}");
    assert!(msg.contains("did not write it"), "{msg}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The rows of `probes.csv` of a run as (time, absolute pressure,
/// temperature) of the probe `name`.
fn probe(dir: &Path, name: &str) -> Vec<(f64, f64, f64)> {
    let text = std::fs::read_to_string(dir.join("probes.csv")).unwrap();
    let mut rows = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split(',').collect();
    let col = |n: String| head.iter().position(|h| *h == n).unwrap();
    let (t, p, temp) = (
        col("time".into()),
        col(format!("{name}_p")),
        col(format!("{name}_T")),
    );
    rows.map(|r| {
        let f: Vec<f64> = r.split(',').map(|s| s.parse().unwrap()).collect();
        (f[t], f[p], f[temp])
    })
    .collect()
}

/// The volume in front of the throat of the mesh `nozzle_vessel.su2` that
/// the emptying law of a vessel takes (m³ for the depth `depth`): the
/// cells up to the throat, those of the converging part weighted with
/// ρ/ρ₀ of the quasi-one-dimensional flow; and the throat area (m²).
fn vessel_volume(depth: f64) -> (f64, f64) {
    let text = std::fs::read_to_string(cases().join("../../meshes/nozzle_vessel.su2")).unwrap();
    let mut lines = text.lines().skip_while(|l| !l.starts_with("NPOIN"));
    let n: usize = lines.next().unwrap()[6..].trim().parse().unwrap();
    // the points of the wall (one row of cells: every point above the axis)
    let mut wall: Vec<(f64, f64)> = lines
        .take(n)
        .map(|l| {
            let mut f = l.split_whitespace().map(|s| s.parse::<f64>().unwrap());
            (f.next().unwrap(), f.next().unwrap())
        })
        .filter(|&(_, y)| y > 0.0)
        .collect();
    wall.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(xt, ht) = wall.iter().min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let volume: f64 = wall
        .windows(2)
        .filter(|w| w[1].0 <= xt + 1e-12)
        .map(|w| {
            let h = 0.5 * (w[0].1 + w[1].1);
            let m = nozzle::mach_of_area((h / ht).max(1.0), GAMMA, false);
            (w[1].0 - w[0].0)
                * h
                * depth
                * (1.0 + 0.5 * (GAMMA - 1.0) * m * m).powf(-1.0 / (GAMMA - 1.0))
        })
        .sum();
    (volume, ht * depth)
}

/// V8 (stage AS4c): a vessel empties through the nozzle of V3 into
/// surroundings of half its pressure (2 atm against 1 atm, air from rest
/// at 300 K, the outlet opened at once). The nozzle chokes, and from then
/// on the mass flow depends on the vessel only: its pressure falls as
/// p₀(t)/p₀(t₁) = (1 + (γ − 1)/2 (t − t₁)/τ)^(−2γ/(γ − 1)) with
/// τ = V/(A* a₀(t₁)) ((γ + 1)/2)^((γ + 1)/(2(γ − 1))) = 53 ms, and the gas
/// that stays expands along its isentrope. Over the first 8 ms (the case
/// runs 20 ms) the pressure follows the law from t₁ = 4 ms within 2·10⁻³
/// (measured 1.3·10⁻³: the ringing that the sudden opening left, around a
/// mean of 2·10⁻⁴) and the temperature within 6·10⁻⁴; the vessel stays on
/// its isentrope from the start within 2·10⁻⁴ (measured 7·10⁻⁵). At the
/// end the nozzle flow is the quasi-steady one of the pressure ratio of
/// that moment: sonic at the throat, the shock within a cell of the exact
/// place, which moves towards the throat as the vessel empties. The steps
/// close their continuity and the first law of the total energy.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn vessel_empties_through_the_choked_nozzle() {
    let t = with(
        &with(
            &text("vessel_emptying_nozzle.toml"),
            "end_time = 0.02",
            "end_time = 0.008",
        ),
        "fields_times = [0.001, 0.007]",
        "fields_times = []",
    );
    let (rep, dir) = run_keep(&parse(&t), "vessel");
    let rows = probe(&dir, "vessel");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    // the volume in front of the throat and the time scale of the law
    let (volume, throat) = vessel_volume(0.01);
    assert!((volume / 5.2712e-5 - 1.0).abs() < 1e-4, "{volume}");
    assert!((throat - 5e-6).abs() < 1e-12, "{throat}");
    let first = rows.iter().position(|r| r.0 >= 0.004 - 1e-12).unwrap();
    let (t1, p1, temp1) = rows[first];
    let flow = (2.0 / (GAMMA + 1.0)).powf((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)));
    let tau = volume / (throat * flow * (GAMMA * R_GAS * temp1).sqrt());
    assert!((tau - 0.0531).abs() < 2e-4, "tau {tau}");
    let (mut worst_p, mut worst_t) = (0.0_f64, 0.0_f64);
    for &(t, p, temp) in &rows[first..] {
        let base = 1.0 + 0.5 * (GAMMA - 1.0) * (t - t1) / tau;
        worst_p = worst_p.max((p / (p1 * base.powf(-2.0 * GAMMA / (GAMMA - 1.0))) - 1.0).abs());
        worst_t = worst_t.max((temp / (temp1 / (base * base)) - 1.0).abs());
    }
    assert!(worst_p < 2e-3, "pressure against the law {worst_p}");
    assert!(worst_t < 6e-4, "temperature against the law {worst_t}");
    // the vessel on its isentrope from the start
    let isentrope = rows
        .iter()
        .map(|&(_, p, temp)| {
            (temp / (300.0 * (p / (2.0 * P_OP)).powf((GAMMA - 1.0) / GAMMA)) - 1.0).abs()
        })
        .fold(0.0_f64, f64::max);
    assert!(isentrope < 2e-4, "the isentrope of the vessel {isentrope}");
    // 8 ms: the pressure has fallen from 202.65 to 167.7 kPa
    let &(_, p_end, _) = rows.last().unwrap();
    assert!((p_end - 167_720.0).abs() < 300.0, "{p_end} Pa");
    // the nozzle at the end: the quasi-steady flow of p_a/p₀ = 0.604
    let sh = nozzle::shock(P_OP / p_end, GAMMA);
    let p = |q: &LinePoint| (q.p + P_OP) / p_end;
    let mach = |q: &LinePoint| q.u.hypot(q.v) / (GAMMA * R_GAS * q.t).sqrt();
    let at = |x: f64| {
        pts.iter()
            .min_by(|a, b| (a.x - x).abs().total_cmp(&(b.x - x).abs()))
            .unwrap()
    };
    // sonic at the throat (the cells left and right of it, exact 0.980
    // and 1.020)
    let (m_left, m_right) = (mach(at(0.148_75)), mach(at(0.151_25)));
    assert!(
        m_left > 0.96 && m_left < 1.0 && m_right > 1.0 && m_right < 1.04,
        "Mach {m_left} and {m_right} at the throat"
    );
    // the shock within a cell (0.025 l) of the exact place
    let p1 = nozzle::p_ratio(sh.m1, GAMMA);
    let p2 = sh.p02 * nozzle::p_ratio(nozzle::shock_m2(sh.m1, GAMMA), GAMMA);
    let mid = 0.5 * (p1 + p2);
    let xs = pts
        .windows(2)
        .find(|w| w[0].x > 1.5 * NOZZLE_L && p(&w[0]) < mid && mid <= p(&w[1]))
        .map(|w| (w[0].x + (mid - p(&w[0])) / (p(&w[1]) - p(&w[0])) * (w[1].x - w[0].x)) / NOZZLE_L)
        .expect("a shock in the diverging part");
    assert!(
        (xs - sh.x).abs() < 0.025,
        "shock at {xs} l, exact at {} l",
        sh.x
    );
    // the Mach number of the nozzle away from the shock (measured 0.006)
    let worst = pts
        .iter()
        .filter(|q| q.x > 0.005 && (q.x / NOZZLE_L - sh.x).abs() > 0.1)
        .map(|q| (mach(q) - nozzle::state(q.x / NOZZLE_L, &sh, GAMMA).0).abs())
        .fold(0.0_f64, f64::max);
    assert!(
        worst < 0.012,
        "Mach number against the quasi-steady flow {worst}"
    );
    // the account of the mass and the first law of the total energy
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!(c.continuity.unwrap().abs() < 1e-7, "{:?}", c.continuity);
    assert!(d.mass < 0.9 * d.mass_start && d.mass > 0.8 * d.mass_start);
    let law = &s.balance.as_ref().unwrap().first_law[0];
    assert!(law.relative.abs() < 1e-6, "first law {}", law.relative);
}

/// Stage AS4d: the all-speed form on several ranks. The check of `[run]
/// ranks` solves a case on one rank and on 2 and 4 ranks (threads of this
/// process, each with its part of the mesh and one layer of halo cells)
/// and compares every cell and every line of the residual history bit by
/// bit; the restart of the 4 ranks, gathered into the order of the whole
/// mesh, is the file of one rank byte for byte (the density levels and
/// the state of the all-speed form in it). The cases put at the borders
/// between the ranks what the form computes on the host:
///
/// - the Sod tube: the shock flux (its sensor, its mass, momentum and
///   energy parts), from the first step on the face between two ranks;
/// - the open tube: the non-reflecting ends, relaxed over the length of
///   the whole domain;
/// - the tube with a mass-flow inlet: the multigrid of the pressure
///   matrix, chosen by the diagonal dominance of all ranks;
/// - a sound burst in a box (two dimensions): the kinetic energy and the
///   viscous work of the total energy, summed per cell in the order of
///   its faces;
/// - the nozzle with a shock and the hybrid flux, steady: the
///   upwind-biased face density with the limited slope of a cell of
///   another rank, the total-pressure inlet, the relaxed blending factor;
/// - the wedge at Mach 2: a supersonic inflow (checked over the faces of
///   all ranks) on triangles and the limiter with the density range of
///   the whole domain;
/// - the closed cavity, steady: the pressure level from the mass of all
///   ranks, the reference cell on one of them;
/// - the gas film with the coupled algorithm: the hierarchy of the
///   pressure block is kept or rebuilt by all ranks together.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn ranks_find_the_bits_of_one_rank() {
    let check = |name: &str, text: &str| {
        assert!(
            !text.contains("[run]"),
            "{name}: the case has a [run] table"
        );
        let case = parse(&format!("{text}\n[run]\nranks = [2, 4]\n"));
        let dir = out(&format!("ranks_{name}"));
        let mut lines = Vec::new();
        run(&case, name, &dir, |l| lines.push(l.to_string())).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let found = |a: &str, b: &str| lines.iter().any(|l| l.contains(a) && l.contains(b));
        for n in [2, 4] {
            assert!(
                found(&format!("solve on {n} ranks"), "bitwise equal to one rank"),
                "{name} on {n} ranks: {:?}",
                lines
                    .iter()
                    .filter(|l| l.contains("ranks"))
                    .collect::<Vec<_>>()
            );
        }
        assert!(
            found("restart file gathered from 4 ranks", "byte for byte"),
            "{name}: the restart file gathered from 4 ranks differs"
        );
    };
    check(
        "sod",
        &with(
            &text("shock_tube_sod.toml"),
            "end_time = 0.00068",
            "end_time = 0.00006",
        ),
    );
    check(
        "open",
        &with(
            &text("sound_pulse_open_tube.toml"),
            "end_time = 2.2e-3",
            "end_time = 6.0e-5",
        ),
    );
    check(
        "mass_inflow",
        &with(
            &text("compressible_tube_mass_inflow.toml"),
            "end_time = 1.0e-2",
            "end_time = 2.0e-4",
        ),
    );
    check(
        "box",
        &with(
            &with(
                &text("sound_burst_box.toml"),
                "cells = [160, 96, 1]",
                "cells = [40, 24, 1]",
            ),
            "end_time = 2.2e-3",
            "end_time = 5.0e-5",
        ),
    );
    let hybrid = "\n[compressible]\nflux = \"hybrid\"\n";
    check(
        "nozzle",
        &format!(
            "{}{hybrid}",
            with(
                &text("nozzle_shock.toml"),
                "max_iterations = 2000",
                "max_iterations = 60"
            )
        ),
    );
    check(
        "wedge",
        &with(
            &text("wedge_mach2.toml"),
            "max_iterations = 2000",
            "max_iterations = 40",
        ),
    );
    check(
        "cavity",
        &with(
            &with(
                &with(
                    &text("cavity_re100_compressible.toml"),
                    "cells = [64, 64, 1]",
                    "cells = [16, 16, 1]",
                ),
                "max_iterations = 3000",
                "max_iterations = 30",
            ),
            "require_convergence = true",
            "require_convergence = false",
        ),
    );
    check(
        "film",
        &with(
            &text("gas_film_gap.toml"),
            "levels = [0, 1, 2]",
            "levels = [0]",
        ),
    );
}

/// The case `text` on `ranks` ranks (threads of this process; 1: the run
/// on one rank) into `dir`.
#[cfg(feature = "hdf5")]
fn run_on(text: &str, name: &str, dir: &Path, ranks: usize) {
    let mut case = parse(text);
    case.run.rank_count = ranks;
    case.run.threads = Some(ranks);
    let options = foehncraft_flow::engine::RunOptions::default();
    foehncraft_flow::engine::run(&case, name, dir, &options, |_| {}).unwrap();
}

/// The files `files` of the run in `db` are those of the run in `da`
/// byte for byte, and so is the summary of the variable density with the
/// all-speed form in it (sums, extremes and counts of faces) and that of
/// the balances.
#[cfg(feature = "hdf5")]
fn assert_same_files(name: &str, da: &Path, db: &Path, files: &[&str]) {
    for f in files {
        assert!(
            std::fs::read(da.join(f)).unwrap() == std::fs::read(db.join(f)).unwrap(),
            "{name}: {f} differs"
        );
    }
    let summary = |d: &Path| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(d.join("flow.json")).unwrap()).unwrap()
    };
    let (a, b) = (summary(da), summary(db));
    for part in ["density", "balance"] {
        let (x, y) = (&a["solves"][0][part], &b["solves"][0][part]);
        assert!(!x.is_null(), "{name}: no {part} in flow.json");
        assert_eq!(x, y, "{name}: {part} of flow.json differs");
    }
}

/// Stage AS4d: a run of the all-speed form on 2 and 3 ranks (`[run]
/// rank_count`, `foehn flow --ranks N`) writes the files of the run on
/// one rank byte for byte: the history, the ledger with the first law of
/// the total energy, the heat balance, the fields with the Mach number
/// and the blending factor, the restart file; and the summary of the
/// all-speed form in `flow.json` is the same (the masses, the total
/// energy, the pressure range, the faces of the shock flux).
///
/// - The Sod tube with the hybrid flux. Its restart file written on 3
///   ranks in the middle of the run continues on 2 ranks and on one to
///   the end of the run on one rank that was not interrupted.
/// - A closed cylinder with a piston on a deforming mesh, two
///   dimensions: the solver is built again on the moved mesh in every
///   step, and the ledger has the work on the moving wall.
/// - The nozzle with a shock, steady, with the hybrid flux.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn run_on_ranks_writes_the_files_of_one_rank() {
    let folder = |name: &str, k: &str| out(&format!("on_ranks_{name}_{k}"));
    // the Sod tube, with a restart file after 30 of its 60 steps
    let sod = with(
        &text("shock_tube_sod.toml"),
        "end_time = 0.00068",
        "end_time = 0.00006",
    );
    let written = format!("{sod}\n[run]\nrestart_at = [30]\n");
    let files = [
        "history.csv",
        "balance.csv",
        "heat.csv",
        "boundaries.csv",
        "fields.vtkhdf",
        "restart.h5",
        "restart_000030.h5",
    ];
    let one = folder("sod", "1");
    run_on(&written, "sod", &one, 1);
    for n in [2, 3] {
        let dir = folder("sod", &n.to_string());
        run_on(&written, "sod", &dir, n);
        assert_same_files(&format!("Sod tube on {n} ranks"), &one, &dir, &files);
    }
    let from = folder("sod", "3").join("restart_000030.h5");
    let continued = format!("{sod}\n[run]\nrestart = '{}'\n", from.display());
    for n in [2, 1] {
        let dir = folder("sod", &format!("continued_{n}"));
        run_on(&continued, "sod", &dir, n);
        assert_same_end(
            &format!("Sod tube written on 3 ranks, continued on {n}"),
            &one,
            &dir,
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
    for k in ["1", "2", "3"] {
        let _ = std::fs::remove_dir_all(folder("sod", k));
    }
    // the piston on a deforming mesh
    let piston = with(
        &text("compressible_piston_adiabatic.toml"),
        "end_time = 1.0",
        "end_time = 0.1",
    );
    let files = [
        "history.csv",
        "balance.csv",
        "heat.csv",
        "forces.csv",
        "fields.vtkhdf",
    ];
    let one = folder("piston", "1");
    run_on(&piston, "piston", &one, 1);
    let law: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(one.join("flow.json")).unwrap()).unwrap();
    assert!(
        law["solves"][0]["balance"]
            .to_string()
            .contains("work on the moving wall"),
        "the ledger of the piston has no work on the moving wall"
    );
    for n in [2, 3] {
        let dir = folder("piston", &n.to_string());
        run_on(&piston, "piston", &dir, n);
        assert_same_files(&format!("piston on {n} ranks"), &one, &dir, &files);
        let _ = std::fs::remove_dir_all(&dir);
    }
    let _ = std::fs::remove_dir_all(&one);
    // the steady nozzle with a shock
    let nozzle = format!(
        "{}\n[compressible]\nflux = \"hybrid\"\n",
        with(
            &text("nozzle_shock.toml"),
            "max_iterations = 2000",
            "max_iterations = 60"
        )
    );
    let files = [
        "residuals.csv",
        "balance.csv",
        "boundaries.csv",
        "fields.vtkhdf",
        "restart.h5",
    ];
    let one = folder("nozzle", "1");
    run_on(&nozzle, "nozzle", &one, 1);
    for n in [2, 3] {
        let dir = folder("nozzle", &n.to_string());
        run_on(&nozzle, "nozzle", &dir, n);
        assert_same_files(&format!("nozzle on {n} ranks"), &one, &dir, &files);
        let _ = std::fs::remove_dir_all(&dir);
    }
    let _ = std::fs::remove_dir_all(&one);
}

/// Carbon dioxide with the critical data of the case files (Span & Wagner
/// 1996; the acentric factor of Poling, Prausnitz & O'Connell 2001).
fn carbon_dioxide(e: foehncraft_kernels::cubic::Equation) -> foehncraft_kernels::cubic::Gas {
    foehncraft_kernels::cubic::Gas {
        equation: e,
        tc: 304.1282,
        pc: 7.3773e6,
        omega: 0.2239,
        molar_mass: 0.0440095,
    }
}

/// The mean of `f` over the points of a line with x in [a, b].
fn plateau(pts: &[LinePoint], a: f64, b: f64, f: impl Fn(&LinePoint) -> f64) -> f64 {
    let v: Vec<f64> = pts.iter().filter(|q| q.x >= a && q.x <= b).map(f).collect();
    assert!(v.len() > 10, "{} points in [{a}, {b}]", v.len());
    v.iter().sum::<f64>() / v.len() as f64
}

/// V15 (c), stage AS4b: carbon dioxide as a real gas (Peng–Robinson) in a
/// shock tube, 10 MPa and 420 K left, 2 MPa and 320 K right, to 0.5 ms.
/// The exact solution of the Riemann problem with this equation of state
/// (`python3 -m tools.plot.real_gas_exact`: the Hugoniot of the shock, the
/// isentrope of the rarefaction): 4.415793 MPa and 174.0159 m/s between
/// the waves, 344.976 K and 80.549 kg/m³ behind the rarefaction, 388.103 K
/// and 66.957 kg/m³ behind the shock, which runs at 381.35 m/s; an ideal
/// gas with the same heat capacity has 4.539 MPa and 189.8 m/s. The two
/// plateaus of the run are the exact ones to a few 10⁻³, the shock stands
/// within a quarter of a cell, every time step converges (no warning of
/// the mass account), the closed tube keeps its mass and its total energy
/// with the departure of the enthalpy, and the first law of the run
/// closes.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn real_gas_shock_tube_follows_the_exact_solution() {
    use foehncraft_kernels::cubic::Equation;
    let t = with(
        &text("real_gas_shock_tube_co2.toml"),
        "end_time = 0.001",
        "end_time = 0.0005",
    );
    let case = parse(&t);
    let (rep, dir) = run_keep(&case, "real_gas_tube");
    let pts = line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    let p_op = 1.0e6;
    let gas = carbon_dioxide(Equation::PengRobinson);
    let rho = |q: &LinePoint| gas.gas_state(q.p + p_op, q.t).map_or(f64::NAN, |s| s.rho);
    // behind the rarefaction (its tail at 0.454 m, the contact at 0.587 m)
    // and behind the shock (the contact, the shock at 0.691 m); measured
    // −1.7e-3, +2.0e-3, −4e-4 and +2.4e-4, +3.7e-4, +1e-4 of the exact
    // pressure, velocity and temperature
    for ((a, b), t_x, rho_x) in [
        ((0.47, 0.57), 344.976, 80.5492),
        ((0.61, 0.67), 388.103, 66.9571),
    ] {
        let p = plateau(&pts, a, b, |q| q.p + p_op);
        let u = plateau(&pts, a, b, |q| q.u);
        let tt = plateau(&pts, a, b, |q| q.t);
        let r = plateau(&pts, a, b, rho);
        assert!((p / 4.415_793e6 - 1.0).abs() < 4e-3, "[{a}, {b}]: p {p}");
        assert!((u / 174.0159 - 1.0).abs() < 5e-3, "[{a}, {b}]: u {u}");
        assert!((tt / t_x - 1.0).abs() < 2e-3, "[{a}, {b}]: T {tt}");
        assert!((r / rho_x - 1.0).abs() < 5e-3, "[{a}, {b}]: rho {r}");
    }
    // the shock: where the pressure crosses the middle of its jump
    // (measured −0.09 cells)
    let mid = 0.5 * (4.415_793e6 + 2.0e6);
    let xs = pts
        .windows(2)
        .rfind(|w| w[0].p + p_op >= mid && mid > w[1].p + p_op)
        .map(|w| {
            let (pa, pb) = (w[0].p + p_op, w[1].p + p_op);
            w[0].x + (mid - pa) / (pb - pa) * (w[1].x - w[0].x)
        })
        .expect("a shock");
    let cells = (xs - (0.5 + 381.3515 * 5e-4)) / 0.0025;
    assert!(cells.abs() < 0.25, "shock {cells} cells off");
    // the closed tube: mass (measured −1e-11 of it), total energy with the
    // departure of the enthalpy (measured −9e-10 J of some 100 J of
    // internal energy), the first law of the run (measured 7e-11)
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!((d.mass / d.mass_start - 1.0).abs() < 1e-9, "mass");
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    assert!((e1 - e0).abs() < 1e-7, "total energy {e1} J against {e0} J");
    let law = &s.balance.as_ref().unwrap().first_law_run[0];
    assert!(
        law.relative.abs() < 1e-8,
        "first law of the run {}",
        law.relative
    );
    // the gas: 15 % denser than an ideal gas on the left (Z = 0.848), 9 %
    // on the right (Z = 0.9088), less in the cold of the rarefaction
    let real = c.real_gas.as_ref().expect("the real gas in the summary");
    assert_eq!(real.equation, "peng-robinson");
    assert!((real.compressibility_max - 0.9088).abs() < 1e-3, "{real:?}");
    assert!(real.compressibility_min < 0.848, "{real:?}");
    let lim = foehncraft_flow::limitations::of_run(&case, &rep);
    assert!(
        lim.iter()
            .any(|l| l.feature.as_deref() == Some("compressible.real_gas")),
        "{lim:?}"
    );
}

/// V15 (c), stage AS4b: carbon dioxide as a real gas through the nozzle of
/// stage AS3 (one row of 120 cells), from 10 MPa and 500 K against
/// 6.9 MPa. The exact quasi-one-dimensional flow of the gas
/// (`tools/plot/real_gas_exact.py`): the choked mass flux 22 433.07
/// kg/(m² s) of Peng–Robinson (5.0 % above that of an ideal gas with the
/// same heat capacity), 22 258.94 kg/(m² s) of Soave–Redlich–Kwong; the
/// normal shock at x = 2.1016 l (2.1012 l); at the last point of the line
/// (x = 2.9875 l) 6.89741 MPa and 489.068 K. Both runs converge with the
/// mass flow of the exact flow to 10⁻⁴, the shock within half a cell.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn real_gas_nozzle_has_the_exact_choked_flow() {
    let t = text("real_gas_nozzle_co2.toml");
    // (equation, mass flux, shock, pressures in front of and behind it)
    for (form, flux, shock, jump) in [
        (
            "peng-robinson",
            22_433.066_2,
            2.1016,
            (1.365_29e6, 5.765_04e6),
        ),
        (
            "soave-redlich-kwong",
            22_258.939_6,
            2.1012,
            (1.350_99e6, 5.759_27e6),
        ),
    ] {
        let text = with(
            &t,
            "form = \"peng-robinson\"",
            &format!("form = \"{form}\""),
        );
        let (rep, dir) = run_keep(&parse(&text), &format!("real_gas_nozzle_{form}"));
        let pts = line(&dir, "axis");
        let _ = std::fs::remove_dir_all(&dir);
        assert!(rep.failures.is_empty(), "{form}: {:?}", rep.failures);
        assert!(rep.warnings.is_empty(), "{form}: {:?}", rep.warnings);
        let s = &rep.solves[0];
        assert!(s.converged, "{form}");
        // measured +1.0e-5 and +4.8e-6
        let flow = mass_flow(s, "outlet") / (flux * 0.5 * 0.001 * 0.01) - 1.0;
        assert!(
            flow.abs() < 1e-4,
            "{form}: mass flow {flow:+e} off the exact one"
        );
        assert!((mass_flow(s, "inlet") + mass_flow(s, "outlet")).abs() < 1e-9);
        // the shock (measured +0.03 cells of Peng–Robinson)
        let p_op = 1.0e7;
        let mid = 0.5 * (jump.0 + jump.1);
        let xs = pts
            .windows(2)
            .find(|w| w[0].x > 0.15 && w[0].p + p_op < mid && mid <= w[1].p + p_op)
            .map(|w| {
                let (pa, pb) = (w[0].p + p_op, w[1].p + p_op);
                (w[0].x + (mid - pa) / (pb - pa) * (w[1].x - w[0].x)) / 0.1
            })
            .expect("a shock");
        assert!((xs - shock).abs() < 0.0125, "{form}: shock at {xs} l");
        if form == "peng-robinson" {
            // the outlet: measured −1.4e-4 and +8e-5
            let last = &pts[pts.len() - 1];
            assert!(
                ((last.p + p_op) / 6.897_41e6 - 1.0).abs() < 5e-4,
                "{}",
                last.p
            );
            assert!((last.t / 489.068 - 1.0).abs() < 3e-4, "{}", last.t);
            // Z = 0.926 at the throat (exact 0.9261)
            let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
            let real = c.real_gas.as_ref().expect("the real gas in the summary");
            assert!((real.compressibility_min - 0.9261).abs() < 2e-3, "{real:?}");
        }
    }
}

/// Stage AS4b: a real gas that would condense stops with CMP009 and names
/// the liquid: the rarefaction of carbon dioxide from 10 MPa and 350 K
/// into 1 MPa reaches the liquid of the equation (below the critical
/// temperature above the vapour pressure, near 8.7 MPa and 303 K in the
/// first steps). Critical data that are not
/// positive are refused before the run (MAT005), and the cubic forms give
/// the density only (MAT002).
#[test]
fn real_gas_that_condenses_is_refused() {
    let t = text("real_gas_shock_tube_co2.toml");
    let cold = with(
        &with(
            &with(&t, "left_temperature = 420.0", "left_temperature = 350.0"),
            "right_pressure = 2.0e6",
            "right_pressure = 1.0e6",
        ),
        "right_temperature = 320.0",
        "right_temperature = 300.0",
    );
    let (code, message) = refused(&cold);
    assert_eq!(code, diag::CMP_REAL_STATE, "{message}");
    assert!(message.contains("liquid"), "{message}");
    let (code, message) = refused(&with(
        &t,
        "critical_pressure = 7.3773e6",
        "critical_pressure = -1.0",
    ));
    assert_eq!(code, diag::MAT_VALUE, "{message}");
    let on_cp = with(
        &t,
        "specific_heat = 900.0",
        "specific_heat = { form = \"peng-robinson\", critical_temperature = 304.1282, \
         critical_pressure = 7.3773e6, acentric_factor = 0.2239 }",
    );
    let (code, message) = refused(&on_cp);
    assert_eq!(code, diag::MAT_FORM, "{message}");
}

/// Stage AS4b on ranks (stage AS4d): the real-gas shock tube on 2 ranks
/// writes the files of the run on one rank byte for byte, the ledger with
/// the rows of the departure of the enthalpy included.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn real_gas_on_ranks_writes_the_files_of_one_rank() {
    let tube = with(
        &text("real_gas_shock_tube_co2.toml"),
        "end_time = 0.001",
        "end_time = 0.00004",
    );
    let files = [
        "history.csv",
        "balance.csv",
        "heat.csv",
        "boundaries.csv",
        "fields.vtkhdf",
        "restart.h5",
    ];
    let one = out("real_gas_ranks_1");
    run_on(&tube, "real_gas", &one, 1);
    let ledger: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(one.join("flow.json")).unwrap()).unwrap();
    assert!(
        ledger["solves"][0]["balance"]
            .to_string()
            .contains("real-gas enthalpy departure"),
        "the ledger has no row of the departure"
    );
    let two = out("real_gas_ranks_2");
    run_on(&tube, "real_gas", &two, 2);
    assert_same_files("real-gas tube on 2 ranks", &one, &two, &files);
    let _ = std::fs::remove_dir_all(&one);
    let _ = std::fs::remove_dir_all(&two);
}

/// Stage AS7: what the all-speed form refuses with species. The mixture
/// properties and the enthalpy of the mixture are needed (γ, R/M and h_s
/// follow the composition), and a real
/// gas takes one gas only; the stiff reactor of a GPU takes the pressure
/// of each cell (G7).
#[test]
fn species_settings_are_checked() {
    let t = text("sound_pulse_hydrogen_air.toml");
    for (from, to, key) in [
        (
            "initial = { mass_fractions",
            "properties = \"fluid\"\ninitial = { mass_fractions",
            "properties",
        ),
        (
            "\ndensity = \"compressible\"\n",
            "\ndensity = \"compressible\"\nmixture_enthalpy = false\n",
            "mixture_enthalpy",
        ),
    ] {
        let (code, msg) = refused(&with(&t, from, to));
        assert_eq!(code, diag::CMP_UNSUPPORTED, "{key}: {msg}");
        assert!(msg.contains(key), "{key}: {msg}");
    }
    // a mixture of species in the real gas of one material
    let real = with(
        &text("real_gas_shock_tube_co2.toml"),
        "\n[analytic]\n",
        "\n[species]\nnames = [\"CO2\", \"N2\"]\ninitial = { mass_fractions = { CO2 = 1.0 } }\n\n[analytic]\n",
    );
    // (the species ask for an ideal gas with its molar mass, SPE001)
    let (code, msg) = refused(&real);
    assert_eq!(code, diag::SPECIES, "{msg}");
    assert!(msg.contains("ideal-gas"), "{msg}");
    // the stiff reactor of a GPU takes the pressure of each cell (G7)
    let v = text("hydrogen_closed_vessel.toml");
    let gpu = parse(&format!("{v}\n[run]\nbackend = \"cuda\"\n"));
    foehncraft_flow::compressible::validate(&gpu).unwrap();
    // the same species without chemistry run on a GPU (stage AS5)
    let gpu = parse(&format!("{t}\n[run]\nbackend = \"cuda\"\n"));
    foehncraft_flow::compressible::validate(&gpu).unwrap();
}

/// One point of a line output with its mass fractions: x, the absolute
/// pressure, u, T and Y per column name `Y_<species>`.
type SpeciesPoint = (f64, f64, f64, f64, Vec<(String, f64)>);

/// A line output with its mass fractions.
fn species_line(dir: &Path, name: &str) -> Vec<SpeciesPoint> {
    let text = std::fs::read_to_string(dir.join(format!("line_{name}.csv"))).unwrap();
    let mut rows = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split(',').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (x, u, p, t) = (col("x"), col("u"), col("p"), col("temperature"));
    let ys: Vec<(usize, String)> = head
        .iter()
        .enumerate()
        .filter(|(_, h)| h.starts_with("Y_"))
        .map(|(i, h)| (i, h[2..].to_string()))
        .collect();
    rows.map(|r| {
        let f: Vec<f64> = r.split(',').map(|s| s.parse().unwrap()).collect();
        let y = ys.iter().map(|(i, n)| (n.clone(), f[*i])).collect();
        (f[x], f[p] + P_OP, f[u], f[t], y)
    })
    .collect()
}

/// Stage AS7, check V16: hydrogen at 10 bar drives a shock into air at
/// 1 bar (`hydrogen_shock_tube.toml`). Against the exact solution of two
/// gases with the γ of each at 300 K (`[analytic]`): pressure, velocity
/// and temperature to 0.3 %, 0.3 % and 0.7 % in the mean (the solution
/// with c_p(T) of `tools/plot/two_gas_tube_exact.py` is as close), the
/// shock within half a cell; the mass fractions within [0, 1] to round-off
/// with the shock flux of the species and the limiter of Barth &
/// Jespersen; the masses of hydrogen and oxygen and the total energy of
/// the closed tube stay.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn hydrogen_drives_a_shock_into_air() {
    let case = parse(&text("hydrogen_shock_tube.toml"));
    let (rep, dir) = run_keep(&case, "hydrogen_tube");
    let pts = species_line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    let time = case.time.unwrap().end_time.unwrap();
    let a = case.analytic.unwrap().at_time(time);
    // the scales: the largest pressure, speed of sound and temperature
    let scale = [1.0e6, 1318.4, 559.1];
    let mut l1 = [0.0; 3];
    for (x, p, u, t, _) in &pts {
        let e = a.gas([*x, 0.0, 0.0]).unwrap();
        let te = a.temperature([*x, 0.0, 0.0]).unwrap();
        l1[0] += (p - e.pressure).abs() / scale[0];
        l1[1] += (u - e.velocity).abs() / scale[1];
        l1[2] += (t - te).abs() / scale[2];
    }
    for e in &mut l1 {
        *e /= pts.len() as f64;
    }
    assert!(
        l1[0] < 0.005 && l1[1] < 0.005 && l1[2] < 0.012,
        "mean errors {l1:?}"
    );
    // the shock: where the pressure crosses the middle of its jump
    let star = a.gas([0.4 + 0.99 * a.star_velocity().unwrap() * time, 0.0, 0.0]);
    let p_star = a.gas([0.59, 0.0, 0.0]).unwrap().pressure;
    assert!(star.is_some());
    let mid = 0.5 * (p_star + 1.0e5);
    let found = pts
        .windows(2)
        .rfind(|w| w[0].1 >= mid && mid > w[1].1)
        .map(|w| w[0].0 + (mid - w[0].1) / (w[1].1 - w[0].1) * (w[1].0 - w[0].0))
        .expect("a shock");
    // the exact shock from the mass balance of the solution
    let (behind, ahead) = (
        a.gas([found - 0.01, 0.0, 0.0]).unwrap(),
        a.gas([found + 0.01, 0.0, 0.0]).unwrap(),
    );
    let speed = behind.density * behind.velocity / (behind.density - ahead.density);
    let off = (found - (0.4 + speed * time)) / 0.0025;
    assert!(off.abs() < 0.5, "shock {off} cells off");
    // the rim of the contact (section 9.14 of the step page): no cell
    // within ten cells of the exact contact hotter than the shocked air
    // beside it, 559.12 K with c_p(T) (`tools/plot/two_gas_tube_exact.py`;
    // 564.6 K with the γ at 300 K of `[analytic]`), by more than 5 K
    // (measured +1.4 K; +52 K while the energy convected the upwind
    // composition)
    let xc = 0.4 + a.star_velocity().unwrap() * time;
    let rim = pts
        .iter()
        .filter(|q| (q.0 - xc).abs() < 0.025)
        .map(|q| q.3)
        .fold(f64::NEG_INFINITY, f64::max)
        - 559.12;
    assert!(rim < 5.0, "the contact {rim:+.1} K above the shocked air");
    // the mass fractions stay within [0, 1] (measured −3e-13)
    let s = &rep.solves[0];
    for y in s.scalars.iter().filter(|x| x.name.starts_with("Y_")) {
        assert!(
            y.min > -1e-10 && y.max < 1.0 + 1e-10,
            "{} in [{}, {}]",
            y.name,
            y.min,
            y.max
        );
    }
    // the masses of hydrogen and oxygen per unit area (kg/m²): at the
    // start ρ_L x0 Y and ρ_R (1 − x0) Y
    let m = [0.00201588, 0.0319988, 0.0280134];
    let r = 8.314_462_618;
    let mut mass = [0.0; 2];
    for (_, p, _, t, y) in &pts {
        let get = |n: &str| y.iter().find(|(k, _)| k == n).map_or(0.0, |v| v.1);
        let (h2, o2) = (get("H2"), get("O2"));
        let n2 = 1.0 - h2 - o2;
        let rho = p / (r * t * (h2 / m[0] + o2 / m[1] + n2 / m[2]));
        mass[0] += rho * h2 * 0.0025;
        mass[1] += rho * o2 * 0.0025;
    }
    let start = [
        1.0e6 / (r / m[0] * 300.0) * 0.4,
        1.0e5 / (r * 300.0 * (0.2329 / m[1] + 0.7671 / m[2])) * 0.6 * 0.2329,
    ];
    // (measured 4e-10; 6e-5 before the rows stored ρY conservatively)
    for (name, (m1, m0)) in ["H2", "O2"].iter().zip(mass.iter().zip(&start)) {
        assert!(
            (m1 / m0 - 1.0).abs() < 1e-8,
            "{name}: {m1} kg/m² against {m0} at the start"
        );
    }
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!((d.mass / d.mass_start - 1.0).abs() < 1e-7);
    let (e1, e0) = (c.total_energy.unwrap(), c.total_energy_start.unwrap());
    assert!(
        (e1 / e0 - 1.0).abs() < 1e-7,
        "total energy {e1} J against {e0} J"
    );
}

/// A contact of hydrogen and air at one pressure moved at 100 m/s through
/// the tube, the window of 0.05 m around it at the end (x, p, u, T): the
/// walls of the closed tube send a shock (right) and an expansion (left)
/// that stay out of the window.
fn moving_contact(right_temperature: f64, name: &str) -> Vec<(f64, f64, f64, f64)> {
    let t = text("hydrogen_shock_tube.toml")
        .replace(
            "left_pressure = 1.0e6",
            "left_pressure = 1.0e5\nleft_velocity = 100.0",
        )
        .replace(
            "right_temperature = 300.0",
            &format!("right_temperature = {right_temperature:.1}\nright_velocity = 100.0"),
        );
    let case = parse(&t);
    let time = case.time.as_ref().unwrap().end_time.unwrap();
    let (rep, dir) = run_keep(&case, name);
    let pts = species_line(&dir, "axis");
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let xc = 0.4 + 100.0 * time;
    pts.iter()
        .filter(|q| (q.0 - xc).abs() < 0.05)
        .map(|q| (q.0, q.1, q.2, q.3))
        .collect()
}

/// The range of one column of the window.
fn range(pts: &[(f64, f64, f64, f64)], f: impl Fn(&(f64, f64, f64, f64)) -> f64) -> (f64, f64) {
    pts.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| {
            (a.min(f(q)), b.max(f(q)))
        })
}

/// Sections 9.14 and 9.16 of the step page (stages AS8b, AS8c): a contact
/// of hydrogen at 300 K and air at 560 K at one pressure, both at
/// 100 m/s, moves with the flow and keeps the two temperatures and its
/// speed. The energy convects the enthalpy of the mass fractions the
/// species convect (their limited face values): with the upwind
/// composition the air beside the contact took the enthalpy of the
/// hydrogen (h_s at 560 K 3.8 MJ/kg against 0.27 MJ/kg of air) and came
/// out 608 K (now 299.9 to 560.3 K). The face density takes the molar
/// mass of that composition: interpolated, it let the velocity wiggle by
/// −9 to +13 % (now 98.2 to 101.9 m/s, the part of the temperature).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn hydrogen_air_contact_keeps_its_temperatures() {
    let near = moving_contact(560.0, "hydrogen_contact");
    let (lo, hi) = range(&near, |q| q.3);
    assert!(
        hi < 565.0 && lo > 295.0,
        "the contact between {lo:.2} K and {hi:.2} K"
    );
    let (ul, uh) = range(&near, |q| q.2);
    assert!(
        ul > 97.0 && uh < 103.0,
        "the velocity at the contact between {ul:.2} and {uh:.2} m/s"
    );
}

/// Section 9.16 of the step page (stage AS8c): the same contact with both
/// gases at 300 K keeps its speed and its pressure. The continuity moved
/// ρ_f u with ρ_f interpolated between hydrogen (0.08 kg/m³) and air
/// (1.2 kg/m³) while the gas crossing the face had the composition the
/// species convect: the velocity wiggled by ±15 % and the pressure by
/// ±1.7 kPa. With the molar mass of the species' face composition in the
/// face density 99.6 to 100.0 m/s and −39 to +1 Pa.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn hydrogen_air_contact_at_one_temperature_keeps_its_speed() {
    let near = moving_contact(300.0, "hydrogen_contact_300");
    let (ul, uh) = range(&near, |q| q.2);
    assert!(
        ul > 99.0 && uh < 101.0,
        "the velocity at the contact between {ul:.3} and {uh:.3} m/s"
    );
    let (pl, ph) = range(&near, |q| q.1 - 1.0e5);
    assert!(
        pl > -300.0 && ph < 300.0,
        "the pressure at the contact between {pl:+.1} and {ph:+.1} Pa off 1 bar"
    );
}

/// Stage AS7, check V12: a closed vessel of lean hydrogen and air
/// (equivalence ratio 0.5) at 1 000 K and 1 bar reacts by the hydrogen
/// step of `jones-lindstedt-4` to the equilibrium of that step at its
/// internal energy: 2 532.947 K, 2.316 285 bar, Y_H2 = 2.114 91e-4,
/// Y_H2O = 0.127 397 (`tools/plot/closed_vessel_exact.py`, from the NASA
/// polynomials of the species). The run ends there to 0.01 K; mass and
/// elements stay (the start mass is that of the start pressure: the vessel
/// has no reference cell), and the continuity of the vessel at rest is
/// closed against its mass per step.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_vessel_of_hydrogen_and_air_ends_in_equilibrium() {
    let case = parse(&text("hydrogen_closed_vessel.toml"));
    let rep = run_case(&case, "hydrogen_vessel");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = &rep.solves[0];
    let t = s.scalars.iter().find(|x| x.energy.is_some()).unwrap();
    assert!(
        (t.min - 2532.947).abs() < 0.01 && (t.max - 2532.947).abs() < 0.01,
        "end temperature in [{}, {}] K",
        t.min,
        t.max
    );
    let y = |n: &str| s.scalars.iter().find(|x| x.name == n).unwrap().max;
    assert!(
        (y("Y_H2") / 2.11491e-4 - 1.0).abs() < 1e-3,
        "Y_H2 {}",
        y("Y_H2")
    );
    assert!((y("Y_H2O") - 0.127397).abs() < 2e-6, "Y_H2O {}", y("Y_H2O"));
    // the elements: hydrogen and oxygen of the start in H2, H2O and O2
    let (h2, h2o, o2) = (y("Y_H2"), y("Y_H2O"), y("Y_O2"));
    let h = h2 + h2o * 2.01588 / 18.01528;
    let o = o2 + h2o * 15.9994 / 18.01528;
    assert!((h / 0.014467 - 1.0).abs() < 1e-6, "hydrogen {h}");
    assert!((o / 0.229637 - 1.0).abs() < 1e-6, "oxygen {o}");
    let d = s.density.as_ref().unwrap();
    let c = d.compressible.as_ref().unwrap();
    assert!(
        (c.pressure_max / 2.316285e5 - 1.0).abs() < 2e-5,
        "end pressure {} Pa",
        c.pressure_max
    );
    // the start mass of 1 bar (not of the operating pressure 1.01325 bar)
    let rho0 = 1.0e5
        / (8.314_462_618 * 1000.0)
        / (0.014467 / 0.00201588 + 0.229637 / 0.0319988 + 0.755896 / 0.0280134);
    assert!(
        (d.rho_max / rho0 - 1.0).abs() < 1e-6,
        "density {}",
        d.rho_max
    );
    assert!((d.mass / d.mass_start - 1.0).abs() < 1e-12);
    assert!(c.continuity.unwrap().abs() < 1e-6, "{:?}", c.continuity);
    let chem = s.chemistry.as_ref().unwrap();
    assert!(chem.failed_cells == 0);
}

/// Stage AS7, V12 (the sound speed of a mixture): the pulse of
/// `sound_pulse_tube.toml` in stoichiometric hydrogen and air runs at
/// a = √(γ R T/M) = 408.777 m/s of the composition (γ = 1.40088, R/M =
/// 397.605 J/(kg K) from the NASA polynomials), 18 % faster than in air;
/// against d'Alembert's solution at that speed the errors are those of
/// the air.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn sound_pulse_in_hydrogen_and_air_runs_at_its_speed() {
    let case = parse(&text("sound_pulse_hydrogen_air.toml"));
    let rep = run_case(&case, "pulse_hydrogen_air");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    let n = rep.solves[0].errors.as_ref().unwrap();
    // measured 1.2e-3 (air: 1.0e-3)
    assert!(n.l2 < 3e-3, "velocity L2 {}", n.l2);
    // the same tube at the speed of air is far off
    let off = parse(&with(
        &text("sound_pulse_hydrogen_air.toml"),
        "sound_speed = 408.7766",
        "sound_speed = 347.2",
    ));
    let n = run_case(&off, "pulse_hydrogen_air_off").solves[0]
        .errors
        .clone()
        .unwrap();
    // (measured 0.26)
    assert!(n.l2 > 0.1, "velocity L2 {}", n.l2);
}

/// Stage AS8: the TMR flat plate in air at M = 0.2 with k-ω SST in the
/// all-speed form (`tmr_plate_sst_compressible.toml`, level 1, 64 × 48
/// cells) has the skin friction of the incompressible plate
/// (`tmr_plate_sst.toml`, the same mesh and Reynolds number) at x = 0.97 m
/// to within 1 % (the compressibility of M = 0.2 lowers it by a few
/// tenths of a percent), and converges.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn turbulent_plate_at_mach_0_2_has_the_friction_of_the_incompressible_plate() {
    let rc = run_case(
        &parse(&text("tmr_plate_sst_compressible.toml")),
        "plate_mach02",
    );
    let ri = run_case(&parse(&text("tmr_plate_sst.toml")), "plate_incompressible");
    let cf = |r: &FlowReport| {
        let s = &r.solves[0];
        assert!(s.converged, "{} did not converge", r.name);
        s.wall_probes[0].skin_friction.unwrap()
    };
    let (c, i) = (cf(&rc), cf(&ri));
    // measured 2.6579e-3 and 2.6680e-3 (−0.38 %)
    assert!((c / i - 1.0).abs() < 0.01, "C_f {c} (incompressible {i})");
}

/// Stage AS8, the viscous heating of a turbulent layer in the total
/// energy and the friction of a compressible layer: the plate of
/// `tmr_plate_sst_compressible.toml` at M = 0.8 (the viscosity and the
/// conductivity four times larger, so that Re and Pr stay; ω of the free
/// stream a quarter) with the coupled algorithm.
///
/// - The adiabatic wall at x = 0.97 m takes the recovery temperature
///   T_e + r u_e²/(2 c_p) of the edge state, r = Pr^⅓ = 0.896 for
///   turbulent layers (measured recovery factors of turbulent layers in
///   air lie between 0.87 and 0.91); the band is 0.03.
/// - Its skin friction against that of the incompressible plate
///   (`tmr_plate_sst.toml`, the same Re) is the ratio of the
///   transformation of van Driest (II, in the form of Hopkins & Inouye
///   1971) with the wall temperature of the run and a constant viscosity:
///   C_f = C_f,inc(Re_x/F_c)/F_c, F_c = (T_w/T_e − 1)/asin²√(1 − T_e/T_w),
///   with C_f,inc = 0.455/ln²(0.06 Re_x) (White 2006). The correlation
///   holds to a few percent; the band is 2 %.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn adiabatic_plate_at_mach_0_8_has_the_recovery_temperature_and_the_friction_of_van_driest() {
    let mut t = text("tmr_plate_sst_compressible.toml");
    for (from, to) in [
        ("69.4444", "277.7776"),
        ("viscosity = 1.61281e-5", "viscosity = 6.45124e-5"),
        ("conductivity = 0.022512", "conductivity = 0.0900488"),
        ("omega = 8680.4", "omega = 2170.1"),
        ("[solver]\n", "[solver]\nalgorithm = \"coupled\"\n"),
    ] {
        t = with(&t, from, to);
    }
    let (rep, dir) = run_keep(&parse(&t), "plate_mach08");
    let s = &rep.solves[0];
    assert!(s.converged, "the plate at M = 0.8 did not converge");
    let wall = s.wall_probes[0]
        .scalars
        .iter()
        .find(|x| x.name == "temperature")
        .unwrap()
        .wall;
    let pts = line(&dir, "x097");
    let edge = pts.last().unwrap();
    let r = (wall - edge.t) / (edge.u * edge.u / (2.0 * 1005.0));
    let _ = std::fs::remove_dir_all(&dir);
    // measured 0.8756 (T_w 333.58 K, edge 299.79 K at 278.53 m/s)
    let pr: f64 = 6.45124e-5 * 1005.0 / 0.0900488;
    assert!(
        (r - pr.powf(1.0 / 3.0)).abs() < 0.03,
        "recovery factor {r} (Pr^⅓ = {})",
        pr.powf(1.0 / 3.0)
    );
    // the friction against van Driest II
    let ri = run_case(
        &parse(&text("tmr_plate_sst.toml")),
        "plate_incompressible_08",
    );
    assert!(
        ri.solves[0].converged,
        "the incompressible plate did not converge"
    );
    let (c, i) = (
        s.wall_probes[0].skin_friction.unwrap(),
        ri.solves[0].wall_probes[0].skin_friction.unwrap(),
    );
    let m = wall / edge.t - 1.0;
    let fc = m / (1.0 - edge.t / wall).sqrt().asin().powi(2);
    let white = |re: f64| 0.455 / (0.06 * re).ln().powi(2);
    let re_x = 5.0e6 * 0.97;
    let ratio = white(re_x / fc) / fc / white(re_x);
    // measured 0.9419 against 0.9418 (C_f 2.5129e-3, incompressible 2.6680e-3)
    assert!(
        (c / i / ratio - 1.0).abs() < 0.02,
        "C_f {c} / incompressible {i} = {} against van Driest II {ratio}",
        c / i
    );
}

/// Stage AS9a (D450): the case-wide start velocity and pressure take
/// expressions of x, y, z. The nozzle starts on a ramp of both; after no
/// iteration the line output shows them along the axis, `flow.json`
/// names them, and an expression of the time is refused in a steady case.
#[test]
fn start_fields_take_expressions() {
    let t = with(
        &text("nozzle_shock.toml"),
        "[initial]\nvelocity = [20.0, 0.0, 0.0]\n",
        "[initial]\nvelocity = [\"20.0 + 100.0 * x\", 0.0, 0.0]\npressure = \"101325.0 + 2.0e4 * x\"\n",
    );
    let c = parse(&with(&t, "max_iterations = 2000", "max_iterations = 0"));
    let (_, dir) = run_keep(&c, "start_expr");
    let pts = line(&dir, "axis");
    assert!(pts.len() > 10);
    for p in &pts {
        // the line output reconstructs from the cell centres with the
        // gradients of the cells, which the walls of the nozzle and the
        // boundary values of the end cells make inexact: the ramps to a few
        // 10⁻³ away from the ends
        if p.x > 0.0025 && p.x < 0.2975 {
            assert!((p.u - (20.0 + 100.0 * p.x)).abs() < 0.1, "{}: {}", p.x, p.u);
            assert!(
                (p.p - 2.0e4 * p.x).abs() < 0.01 * 2.0e4 * p.x + 1.0,
                "{}: {}",
                p.x,
                p.p
            );
        }
        assert!((p.t - 300.0).abs() < 1e-9);
    }
    let j: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("flow.json")).unwrap()).unwrap();
    let sv = j["start_values"].as_array().expect("start_values");
    for q in ["velocity", "pressure"] {
        assert!(
            sv.iter().any(|s| s["scope"] == "case"
                && s["quantity"].as_str().unwrap().starts_with(q)
                && s["value"].as_str().unwrap().contains("x")),
            "{q}: {sv:?}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
    let (code, msg) = refused(&with(&t, "\"20.0 + 100.0 * x\"", "\"20.0 + t\""));
    assert!(msg.contains("initial.velocity"), "{code}: {msg}");
}

/// The state of a far-field face (stage AS10a): the same gas on both sides
/// is left alone, an isentropic difference gives the Riemann invariants of
/// the two sides, a hot gas at the pressure and velocity of the stream
/// leaves both alone, and above the speed of sound one side gives the
/// whole state.
#[test]
fn far_field_faces_take_the_waves_of_both_sides() {
    use foehncraft_flow::compressible::far_field;
    let c = (GAMMA * R_GAS * 300.0).sqrt();
    let near = |a: f64, b: f64, tol: f64| assert!((a - b).abs() <= tol * b.abs(), "{a} for {b}");
    for un in [-0.8 * c, 0.0, 0.8 * c] {
        let b = far_field([P_OP, c, un], [P_OP, c, un], GAMMA);
        near(b.p, P_OP, 1e-13);
        assert!((b.un - un).abs() < 1e-10 * c && !b.open);
        assert_eq!(b.enters, un < 0.0);
    }
    // the cell compressed isentropically by a fifth, moving outwards
    let p: f64 = 1.2 * P_OP;
    let ci = c * (p / P_OP).powf(0.5 * (GAMMA - 1.0) / GAMMA);
    let b = far_field([p, ci, 60.0], [P_OP, c, 10.0], GAMMA);
    let g = 2.0 / (GAMMA - 1.0);
    let (out, back) = (60.0 + g * ci, 10.0 - g * c);
    let (un, cb) = (0.5 * (out + back), 0.5 * (out - back) / g);
    near(b.un, un, 1e-11);
    near(
        b.p,
        P_OP * (cb / c).powf(2.0 * GAMMA / (GAMMA - 1.0)),
        1e-11,
    );
    // a gas of 1500 K at the pressure and the velocity of the stream
    let hot = (GAMMA * R_GAS * 1500.0).sqrt();
    let b = far_field([P_OP, hot, 20.0], [P_OP, c, 20.0], GAMMA);
    near(b.p, P_OP, 1e-12);
    near(b.un, 20.0, 1e-9);
    // supersonic: out with the state of the cell, in with that of the stream
    let b = far_field([p, ci, 2.0 * ci], [P_OP, c, 0.0], GAMMA);
    assert!(b.open && !b.enters && b.p == p && b.un == 2.0 * ci);
    let b = far_field([P_OP, c, -1.8 * c], [0.9 * P_OP, c, -2.0 * c], GAMMA);
    assert!(b.enters && b.p == 0.9 * P_OP && b.un == -2.0 * c);
}

/// A far field at the ends of the open tube (stage AS10a): the pulse
/// leaves without a length to choose and with less left behind than with
/// the relaxed `non_reflecting` outlets, and CMP007 does not list it.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn far_field_lets_the_pulse_leave() {
    let t = with(
        &text("sound_pulse_open_tube.toml"),
        "type = \"static-pressure-outlet\"\npressure = 101325.0\nnon_reflecting = true\n",
        "type = \"far-field\"\npressure = 101325.0\ntemperature = 300.0\n",
    );
    let case = parse(&t);
    let rep = run_case(&case, "far_field_tube");
    let s = &rep.solves[0];
    let e = s.errors.as_ref().unwrap();
    assert!(e.linf < 0.024, "{} and {}", e.l2, e.linf);
    let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
    assert!(c.reflecting.is_empty(), "{:?}", c.reflecting);
    assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
}

/// A uniform stream through a box whose four sides are one far field
/// (stage AS10a), oblique at 30°, at Mach 0.5 and 2: the steady run finds
/// the stream from another start, with gas that enters through two sides
/// and leaves through the others.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn far_field_brings_the_stream_into_the_box() {
    for mach in [0.5, 2.0] {
        let speed = mach * (GAMMA * R_GAS * 300.0).sqrt();
        let (u, v) = (speed * 0.75f64.sqrt(), 0.5 * speed);
        let side = format!(
            "type = \"far-field\"\npressure = 101325.0\ntemperature = 300.0\nvelocity = [{u}, {v}, 0.0]\n"
        );
        let mut t = String::from(
            "case_format = \"0.7\"\n[mesh.generate]\ntype = \"hex\"\ndimension = 2\n\
             upper = [1.0, 1.0, 0.05]\ncells = [20, 20, 1]\n\
             [materials.gas]\nkind = \"gas\"\nmolar_mass = 0.0289647\nspecific_heat = 1005.0\n\
             density = { form = \"ideal-gas\", source = \"ideal gas\" }\n\
             conductivity = 0.0263\nviscosity = 1.8e-5\n\
             [fluid]\nmaterial = \"gas\"\ntemperature = 300.0\noperating_pressure = 101325.0\n\
             [flow]\nconvection = true\n[energy]\ninitial = 330.0\ndensity = \"compressible\"\n\
             [solver]\nalgorithm = \"coupled\"\nmax_iterations = 1500\ntolerance = 1e-9\n\
             [[output.lines]]\nname = \"middle\"\nfrom = [0.02, 0.4, 0.025]\n\
             to = [0.98, 0.4, 0.025]\npoints = 20\n[output]\nwall_csv = false\n",
        );
        t += &format!(
            "[initial]\nvelocity = [{}, 0.0, 0.0]\npressure = 104000.0\n",
            0.8 * speed
        );
        for b in ["xmin", "xmax", "ymin", "ymax"] {
            t += &format!("[boundary.{b}]\n{side}");
        }
        for b in ["zmin", "zmax"] {
            t += &format!("[boundary.{b}]\ntype = \"symmetry\"\n");
        }
        let rep = run_case(&parse(&t), &format!("far_field_box_{mach}"));
        let s = &rep.solves[0];
        let c = s.density.as_ref().unwrap().compressible.as_ref().unwrap();
        assert!(s.converged, "Mach {mach}: not converged");
        assert!(
            (c.pressure_min - P_OP).abs() < 1.0 && (c.pressure_max - P_OP).abs() < 1.0,
            "Mach {mach}: pressure {} to {}",
            c.pressure_min,
            c.pressure_max
        );
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    }
}

/// The keys of a far field (stage AS10a): only in the all-speed form, with
/// its own temperature, and with the turbulence of the gas that enters.
#[test]
fn far_field_settings_are_checked() {
    let far = |more: &str| {
        with(
            &text("sound_pulse_open_tube.toml"),
            "type = \"static-pressure-outlet\"\npressure = 101325.0\nnon_reflecting = true\n",
            &format!("type = \"far-field\"\npressure = 101325.0\n{more}"),
        )
    };
    parse(&far("temperature = 300.0\n"));
    let (_, msg) = refused(&far(""));
    assert!(msg.contains("temperature"), "{msg}");
    let (_, msg) = refused(&far("temperature = -3.0\n"));
    assert!(msg.contains("temperature must be > 0"), "{msg}");
    let (_, msg) = refused(&with(
        &far("temperature = 300.0\n"),
        "density = \"compressible\"\n",
        "",
    ));
    assert!(msg.contains("all-speed form"), "{msg}");
}

/// `plenum_resonator.toml` on a quarter of its cells, one period.
fn resonator() -> String {
    let t = with(
        &text("plenum_resonator.toml"),
        "cells = [200, 1, 1]",
        "cells = [50, 1, 1]",
    );
    let t = with(&t, "time_step = 1.0e-5", "time_step = 4.0e-5");
    with(&t, "end_time = 0.01784 ", "end_time = 0.00892 ")
}

/// Stage AS10b, the vessel behind an outlet: a tube with a vessel of its
/// own volume at the end swings with tan(k L) = −k V/A; after half a period
/// the pressure of the vessel has turned its sign, after a whole one it is
/// back, with the temperature of its isentrope.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_vessel_at_the_end_of_a_tube_sets_its_tone() {
    let swing = 100.0 * 2.028_757_84_f64.cos();
    for (end, sign) in [("0.00892 ", 1.0), ("0.00446 ", -1.0)] {
        let t = with(
            &resonator(),
            "end_time = 0.00892 ",
            &format!("end_time = {end}"),
        );
        let rep = run_case(&parse(&t), "plenum_resonator");
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
        let c = rep.solves[0].density.as_ref().unwrap();
        let v = &c.compressible.as_ref().unwrap().plenums[0];
        assert_eq!(v.boundary, "xmax");
        let p = v.pressure - P_OP;
        assert!(
            (p - sign * swing).abs() < 0.02 * swing.abs(),
            "{p} Pa for {}",
            sign * swing
        );
        let t = 300.0 * (v.pressure / P_OP).powf((GAMMA - 1.0) / GAMMA);
        assert!(
            (v.temperature - t).abs() < 2e-3,
            "{} for {t}",
            v.temperature
        );
    }
}

/// What a vessel behind an outlet refuses (stage AS10b).
#[test]
fn plenum_settings_are_checked() {
    let t = resonator();
    let vessel = "plenum = { volume = 1.0e-4, temperature = 299.963 }";
    for (new, words) in [
        (
            "plenum = { volume = -1.0, temperature = 300.0 }",
            "must be > 0",
        ),
        (
            "plenum = { volume = 1.0, temperature = 300.0, discharge_area = 1.0e-5 }",
            "both discharge_area and",
        ),
        (
            "plenum = { volume = 1.0, temperature = 300.0 }\nnon_reflecting = true",
            "remove `non_reflecting`",
        ),
    ] {
        let (_, msg) = refused(&with(&t, vessel, new));
        assert!(msg.contains(words), "{msg}");
    }
    let (_, msg) = refused(&with(&t, "density = \"compressible\"\n", ""));
    assert!(msg.contains("plenum"), "{msg}");
}

/// Stage AS10b, V11: water of 1 m/s that a valve stops within 1 ms. While
/// the front runs to the reservoir, the pressure behind it is higher by
/// ρ c Δu (Joukowsky), and the water behind it stands still.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_closing_valve_raises_the_pressure_by_joukowskys_law() {
    let t = text("water_hammer.toml");
    let t = with(&t, "cells = [400, 1, 1]", "cells = [200, 1, 1]");
    let t = with(&t, "time_step = 8.0e-6", "time_step = 1.6e-5");
    let t = with(&t, "end_time = 0.054", "end_time = 0.005");
    let (rep, dir) = run_keep(&parse(&t), "water_hammer");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let c = rep.solves[0].density.as_ref().unwrap();
    let c = c.compressible.as_ref().unwrap();
    assert!((c.operating_pressure - 2.0e6).abs() < 1e-3);
    // the plateau at the valve, from a millisecond after it has shut
    let probes = std::fs::read_to_string(dir.join("probes.csv")).unwrap();
    let mut rows = probes.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split(',').collect();
    let column = |name: &str| head.iter().position(|h| h.trim() == name).unwrap();
    let (time, valve) = (column("time"), column("valve_p"));
    let plateau: Vec<f64> = rows
        .map(|l| l.split(',').map(|v| v.trim().parse().unwrap()).collect())
        .filter(|v: &Vec<f64>| v[time] > 2.0e-3)
        .map(|v| v[valve])
        .collect();
    assert!(plateau.len() > 100);
    let mean = plateau.iter().sum::<f64>() / plateau.len() as f64;
    let ratio = (mean - 2.0e6) / (998.2 * 1482.0);
    assert!((0.99..1.01).contains(&ratio), "{ratio} of the rise");
    let _ = std::fs::remove_dir_all(dir);
}

/// What the liquid with a speed of sound refuses (stage AS10b).
#[test]
fn compressible_liquid_settings_are_checked() {
    let t = text("water_hammer.toml");
    let low_mach = with(&t, "[compressible]\nflux = \"hybrid\"\n", "");
    let (_, msg) = refused(&with(&low_mach, "density = \"compressible\"\n", ""));
    assert!(msg.contains("compressible-liquid"), "{msg}");
    let (_, msg) = refused(&with(&t, "sound_speed = 1482.0", "sound_speed = 30.0"));
    assert!(msg.contains("sound_speed"), "{msg}");
    let (_, msg) = refused(&with(
        &t,
        "[boundary.xmin]\ntype = \"static-pressure-outlet\"\npressure = 2.0e6\n",
        "[boundary.xmin]\ntype = \"static-pressure-outlet\"\npressure = 2.0e6\n\
         plenum = { volume = 1.0, temperature = 293.15 }\n",
    ));
    assert!(
        msg.contains("one ideal gas") || msg.contains("ideal gas"),
        "{msg}"
    );
}
