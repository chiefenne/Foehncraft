//! The deforming mesh (D91, stage MS0 of the moving solids plan): checks
//! MS0.1 (a uniform flow on a deforming mesh stays uniform to round-off,
//! the space conservation law) and MS0.2 (the L22 piston: a slow adiabatic
//! compression keeps p₀ V^γ, the error falls as Δt²), and the refusals
//! MOV001 to MOV004.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

const R_GAS: f64 = 8.314462618 / 0.0289647;
const CP: f64 = 1005.0;
const P_OP: f64 = 101_325.0;
const V0: f64 = 0.02 * 0.04 * 0.002;

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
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
    // (tests run the same case at once: each run has its own folder)
    static RUNS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let k = RUNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "foehncraft_motion_{name}_{}_{k}",
        std::process::id()
    ));
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// The code and message a case text is refused with.
fn refused(text: &str, name: &str) -> (String, String) {
    let dir = std::env::temp_dir().join(format!("foehncraft_motion_{name}_{}", std::process::id()));
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, name, &dir, |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    let _ = std::fs::remove_dir_all(&dir);
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// MS0.1: the uniform flow of motion_free_stream.toml on a mesh whose
/// inner nodes swing by up to 3 cm stays uniform to round-off, for the
/// three cell types of the test mesher and the three time schemes.
#[test]
fn uniform_flow_on_a_deforming_mesh_stays_uniform() {
    let base = text("motion_free_stream.toml").replace("end_time = 0.5", "end_time = 0.2");
    for (name, set) in [
        ("hex_bdf2", ("", "")),
        ("poly", ("type = \"hex\"", "type = \"poly\"")),
        ("tet", ("type = \"hex\"", "type = \"tet\"")),
        ("bdf1", ("scheme = \"bdf2\"", "scheme = \"bdf1\"")),
        ("cn", ("scheme = \"bdf2\"", "scheme = \"crank-nicolson\"")),
    ] {
        let t = if set.0.is_empty() {
            base.clone()
        } else {
            base.replace(set.0, set.1)
        };
        let rep = run_case(&parse(&t), name);
        let s = &rep.solves[0];
        let m = s.transient.as_ref().unwrap().mesh_motion.as_ref().unwrap();
        assert!(m.closure_max < 1e-13, "{name}: closure {}", m.closure_max);
        assert!(
            m.volume_ratio_min < 0.9 && m.volume_ratio_max > 1.1,
            "{name}: the mesh did not deform ({m:?})"
        );
        let b = |n: &str| s.boundaries.iter().find(|b| b.name == n).unwrap();
        let (inl, outl) = (b("xmin"), b("xmax"));
        assert!(
            (inl.mass_flow + outl.mass_flow).abs() < 1e-12 * outl.mass_flow,
            "{name}: mass flows {} and {}",
            inl.mass_flow,
            outl.mass_flow
        );
        // p = 0 everywhere: ½ρU² = 0.5 Pa is the scale
        assert!(
            inl.mean_pressure.abs() < 1e-10,
            "{name}: inlet pressure {}",
            inl.mean_pressure
        );
        let r = &s.residuals;
        assert!(
            r.momentum.iter().all(|x| *x < 1e-12) && r.continuity < 1e-12,
            "{name}: residuals {r:?}"
        );
    }
}

/// p₀ at the end of the adiabatic piston run with the step `dt` until
/// `end`, and the exact p₀(0) (V₀/V)^γ of the volume at that time.
fn piston(dt: f64, end: f64) -> (f64, f64, FlowReport) {
    let t = text("motion_piston_adiabatic.toml")
        .replace("time_step = 0.01", &format!("time_step = {dt}"))
        .replace("end_time = 1.0", &format!("end_time = {end}"));
    let rep = run_case(&parse(&t), &format!("piston_{dt}_{end}"));
    let s = &rep.solves[0];
    let v = s
        .transient
        .as_ref()
        .unwrap()
        .mesh_motion
        .as_ref()
        .unwrap()
        .volume;
    let gamma = CP / (CP - R_GAS);
    let exact = P_OP * (V0 / v).powf(gamma);
    (s.density.as_ref().unwrap().p0, exact, rep)
}

/// MS0.2, the L22 piston: compressed to a quarter of its volume, the gas
/// is on the isentrope to the time error of BDF2, which falls as Δt²; the
/// mass stays to round-off and the heat ledger of every step closes.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn piston_compression_keeps_p_v_gamma() {
    let (p1, e1, rep) = piston(0.01, 0.5);
    let (p2, e2, _) = piston(0.005, 0.5);
    let (err1, err2) = ((p1 / e1 - 1.0).abs(), (p2 / e2 - 1.0).abs());
    // the top dead centre: V = V₀/4, p₀ = 4^γ p₀(0) = 705.5 kPa
    assert!((e1 / 705_500.75 - 1.0).abs() < 1e-6, "exact p₀ {e1}");
    assert!(err1 < 1e-3, "p₀ {p1} against {e1}");
    let order = (err1 / err2).log2();
    assert!(
        (1.8..2.2).contains(&order),
        "order {order} ({err1:e}, {err2:e})"
    );
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    assert!((d.mass - d.mass_start).abs() < 1e-13 * d.mass_start);
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    // uniform, on T = T₀ (V₀/V)^(γ−1) = 522.2 K to the time error
    let te = 300.0 * (e1 / P_OP).powf(R_GAS / CP);
    assert!(
        (t.max - t.min) < 1e-8 * t.max,
        "T from {} to {}",
        t.min,
        t.max
    );
    assert!((t.max / te - 1.0).abs() < 1e-3, "T {} against {te}", t.max);
    let tr = s.transient.as_ref().unwrap();
    assert!(
        tr.heat_relative_max.unwrap() < 1e-8,
        "heat ledger {:?}",
        tr.heat_relative_max
    );
    // the whole period: back at the start pressure
    let (p, e, _) = piston(0.01, 1.0);
    assert!((e / P_OP - 1.0).abs() < 1e-12);
    assert!((p / e - 1.0).abs() < 1e-4, "p₀ {p} after the period");
}

/// The first law of the L22 piston: the low-Mach form books the work of
/// p₀ on the piston as its own row `work on the moving wall`, and the
/// content of the closed volume is its internal energy U = H − p₀V. Over
/// the compression to a quarter of the volume the piston does
/// (p₂V₂ − p₁V₁)/(γ − 1) = 0.3003 J on the gas, which the gas stores as
/// internal energy; in every step and over the run the table closes as
/// the heat balance does, the side walls (whose nodes slide) and the
/// floor do no work, and over the whole period the work returns to zero
/// with the time error of p₀.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn piston_work_is_the_change_of_internal_energy() {
    use foehncraft_flow::first_law::Group;
    let gamma = CP / (CP - R_GAS);
    let (p, exact, rep) = piston(0.01, 0.5);
    let s = &rep.solves[0];
    let b = s.balance.as_ref().unwrap();
    let run = &b.first_law_run[0];
    assert!(run.internal_energy && run.region == "domain" && run.unit == "J");
    let work: Vec<_> = run
        .rows
        .iter()
        .filter(|r| r.name == "work on the moving wall")
        .collect();
    let top = work
        .iter()
        .find(|r| r.boundary.as_deref() == Some("ymax"))
        .expect("no work on the piston");
    assert_eq!(top.group, Group::Work);
    for r in &work {
        if r.boundary.as_deref() != Some("ymax") {
            assert!(
                r.value.abs() < 1e-12 * top.value,
                "work on {:?}: {}",
                r.boundary,
                r.value
            );
        }
    }
    // the exact work of the isentrope, and that of the p₀ the run reached
    let w_exact = P_OP * V0 * ((exact / P_OP) * 0.25 - 1.0) / (gamma - 1.0);
    let w_run = (p * V0 * 0.25 - P_OP * V0) / (gamma - 1.0);
    assert!((w_exact - 0.30033).abs() < 1e-4, "exact work {w_exact}");
    // (the rows of the run are the rates of its steps times Δt: the BDF2
    // differences of the content add up to its change only up to a part
    // of the change of the first and the last step, here 10⁻³)
    assert!(
        (run.e_work / w_run - 1.0).abs() < 2e-3,
        "work {} J against (p₂V₂ − p₁V₁)/(γ − 1) = {w_run} J",
        run.e_work
    );
    assert!(
        (run.e_work / w_exact - 1.0).abs() < 1e-3,
        "work {} J against the isentrope {w_exact} J",
        run.e_work
    );
    // an adiabatic closed gas: the work is the change of U, the kinetic
    // energy of the slow compression is a small part of it
    assert!(
        run.e_in < 1e-9 * w_exact && run.e_out < 1e-9 * w_exact,
        "crossing {} J, {} J: {:#?}",
        run.e_in,
        run.e_out,
        run.rows
    );
    // (the only source is the viscous dissipation the kinetic energy loses,
    // 1.6·10⁻⁹ J without `viscous_heating`)
    assert!(
        run.e_source.abs() < 1e-7 * run.e_work,
        "sources {}",
        run.e_source
    );
    assert!(run.relative.abs() < 1e-8, "run balance {}", run.relative);
    let row = |n: &str| run.rows.iter().find(|r| r.name == n).unwrap().value;
    let u = row("enthalpy") + row("pressure, −p₀ V");
    assert!(
        (u / run.e_work - 1.0).abs() < 1e-6,
        "ΔU {u} J, work {} J",
        run.e_work
    );
    // every step
    let last = &b.first_law[0];
    assert!(last.internal_energy, "the last step has no table of U");
    let tr = s.transient.as_ref().unwrap();
    assert!(tr.heat_relative_max.unwrap() < 1e-8);
    // the whole period: what the piston did it takes back
    let (_, _, rep) = piston(0.01, 1.0);
    let run = &rep.solves[0].balance.as_ref().unwrap().first_law_run[0];
    assert!(
        run.e_work.abs() < 1e-3 * w_exact,
        "work over the period {} J",
        run.e_work
    );
    assert!(
        run.balance.abs() < 1e-8 * w_exact,
        "period balance {} J",
        run.balance
    );
}

/// The gas at a wall that accelerates (D154, crate::buoyancy "Walls that
/// accelerate"): the chamber of engine_piston_expression.toml over a
/// quarter revolution, to 270 degrees of crank angle, where the piston
/// runs at r ω = 5.40 m/s. An even compression has u = (x/H) Ḣ, so the
/// kinetic energy of the gas is m Ḣ²/6, on 12 cell layers with the
/// velocities of the cell centres (1 − 1/(4·12²)) of it. With a zero wall
/// row of the pressure gradient the cell layer at the piston had about
/// half of its velocity and the gas 15 % less kinetic energy; the
/// kinetic-energy book then missed 4.7 % of the piston's work.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn gas_follows_a_piston_that_accelerates() {
    let t = text("engine_piston_expression.toml");
    assert!(t.contains("end_time = 0.05"), "the case no longer ends so");
    let t = t.replace("end_time = 0.05", "end_time = 0.0125");
    let rep = run_case(&parse(&t), "piston_layers");
    let s = &rep.solves[0];
    let mass = s.density.as_ref().unwrap().mass;
    // the crank-slider at 270 degrees: dH/dt = −r ω
    let speed = 0.043 * 2.0 * std::f64::consts::PI * 20.0;
    let exact = mass * speed * speed / 6.0 * (1.0 - 1.0 / (4.0 * 144.0));
    let run = s.balance.as_ref().unwrap().run.as_ref().unwrap();
    let ke = &run.kinetic_energy;
    assert!(
        (ke.energy / exact - 1.0).abs() < 2e-3,
        "kinetic energy {} J against {exact} J",
        ke.energy
    );
    // the book of the kinetic energy closes: the work of the piston is
    // the pressure on its face, which takes the normal gradient too
    assert!(
        ke.relative.abs() < 5e-3,
        "numerical dissipation {:e} of the largest term (pressure part {:e} J)",
        ke.relative,
        ke.pressure_dissipation
    );
    assert!(
        rep.warnings.iter().all(|w| w.code != "BAL003"),
        "{:?}",
        rep.warnings
    );
}

/// MOV001 to MOV004: a steady case, a folding displacement, an inlet that
/// moves out of its plane and a closed volume of constant density that is
/// compressed are refused with their codes.
#[test]
fn deforming_mesh_settings_are_checked() {
    let free = text("motion_free_stream.toml");
    let steady = free.replace(
        "[time]\nscheme = \"bdf2\"\ntime_step = 0.01\nend_time = 0.5\n",
        "",
    );
    let (code, msg) = refused(&steady, "steady");
    assert_eq!(code, "MOV001", "{msg}");
    let fold = free
        .replace("amp = 0.03", "amp = 0.5")
        .replace("end_time = 0.5", "end_time = 0.2");
    let (code, msg) = refused(&fold, "fold");
    assert_eq!(code, "MOV002", "{msg}");
    let inlet = free.replace(
        "\"amp * sin(pi * x) * sin(4 * pi * y) * sin(freq * t)\"",
        "\"0.01 * sin(freq * t)\"",
    );
    let (code, msg) = refused(&inlet, "inlet");
    assert_eq!(code, "MOV003", "{msg}");
    assert!(msg.contains("xmin"), "{msg}");
    let incompressible = text("motion_piston_adiabatic.toml")
        .replace("density = \"variable\"\n", "")
        .replace("thermodynamic_pressure = \"closed-volume\"", "#")
        .replace("end_time = 1.0", "end_time = 0.05");
    let (code, msg) = refused(&incompressible, "closed");
    assert_eq!(code, "MOV004", "{msg}");
}

/// MS0 part 2: the restart file of a deforming mesh holds the nodes, the
/// volumes of the level before and the swept volumes of the last step; a
/// run continued from it (BDF2, so the sweep of the step before enters)
/// ends bitwise as the run without the interruption (D42), and a restart
/// whose nodes the displacement does not put there is refused (MOV001).
#[cfg(feature = "hdf5")]
#[test]
fn deforming_mesh_restart_continues_bit_identically() {
    use foehncraft_flow::restart;
    let base = text("motion_free_stream.toml")
        .replace("end_time = 0.5", "end_time = 0.2")
        .replace(
            "[initial]\nvelocity = [1.0, 0.0, 0.0]",
            "[initial]\nvelocity = [0.0, 0.0, 0.0]",
        )
        + "\n[run]\nrestart_at = [8]\n";
    let dir = |n: &str| {
        std::env::temp_dir().join(format!("foehncraft_motion_{n}_{}", std::process::id()))
    };
    let (da, db) = (dir("restart_full"), dir("restart_cont"));
    run(&parse(&base), "motion", &da, |_| {}).unwrap();
    let from = da.join("restart_000008.h5");
    let g = restart::read(&from)
        .unwrap()
        .geometry
        .expect("the nodes in the file");
    assert_eq!(g.volumes.len(), 2, "Vⁿ and Vⁿ⁻¹");
    assert_eq!(g.swept.len(), 1, "δVⁿ");
    let cont = base.replace(
        "restart_at = [8]",
        &format!("restart = '{}'", from.display()),
    );
    let rep = run(&parse(&cont), "motion", &db, |_| {}).unwrap();
    for f in ["restart.h5", "fields.vtkhdf"] {
        assert!(
            std::fs::read(da.join(f)).unwrap() == std::fs::read(db.join(f)).unwrap(),
            "{f} of the continued run differs"
        );
    }
    let m = rep.solves[0]
        .transient
        .as_ref()
        .unwrap()
        .mesh_motion
        .as_ref()
        .unwrap();
    assert!(
        m.volume_ratio_min < 0.9,
        "the range of the whole run ({m:?})"
    );
    // another displacement than the one the file was written with
    let other = cont.replace("amp = 0.03", "amp = 0.02");
    let (code, msg) = refused(&other, "restart_other");
    assert_eq!(code, "MOV001", "{msg}");
    assert!(msg.contains("displacement changed"), "{msg}");
    let _ = std::fs::remove_dir_all(&da);
    let _ = std::fs::remove_dir_all(&db);
}
