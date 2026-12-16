//! A body moved by the flow, which moves the mesh (relief valve stage RV2,
//! with the morphing of MS1 and the seal of MS3): the plate of
//! relief_valve_cold_blowdown.toml lifts off with the acceleration of its
//! net force, a closed seal holds the box, a restart continues bit for bit,
//! and the settings are checked (MOV010).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

/// The blowdown case cut to `steps` time steps of 20 µs.
fn text(steps: usize) -> String {
    std::fs::read_to_string(cases().join("relief_valve_cold_blowdown.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace(
            "end_time = 0.08",
            &format!("end_time = {:e}", steps as f64 * 2e-5),
        )
        .replace("fields_times = [0.004, 0.012, 0.03]", "fields_times = []")
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn dir(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_valve_{name}_{}", std::process::id()))
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let d = dir(name);
    let rep = run(&parse(text), name, &d, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&d);
    rep
}

fn body(rep: &FlowReport) -> foehncraft_flow::valve::DrivenSummary {
    rep.solves[0]
        .transient
        .as_ref()
        .unwrap()
        .mesh_motion
        .as_ref()
        .unwrap()
        .body
        .clone()
        .expect("the body's summary")
}

/// The code and message a case text is refused with.
fn refused(text: &str, name: &str) -> (String, String) {
    let d = dir(name);
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, name, &d, |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    let _ = std::fs::remove_dir_all(&d);
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// The plate leaves its seat at once: (p_box − p_out)·0.5 m against a
/// 25 kN/m preload gives 717 m/s² on 20 kg/m, so after 10 steps of 20 µs
/// the lift is ½ a t² = 14 µm, a little less as the box pressure under
/// the plate drops.
#[test]
fn plate_lifts_off_with_its_net_force() {
    let rep = run_case(&text(10), "pop_off");
    let b = body(&rep);
    assert_eq!(b.morphing, "harmonic");
    assert_eq!(b.mode, "free", "{b:?}");
    let a = ((1.8e5 - 101_325.0) * 0.5 - 2.5e4) / 20.0;
    let ideal = 0.5 * a * 2e-4 * 2e-4;
    assert!(
        b.lift > 0.7 * ideal && b.lift <= 1.0001 * ideal,
        "lift {} against {ideal}",
        b.lift
    );
    assert!(b.events.iter().any(|e| e.1 == "lift-off"), "{:?}", b.events);
    assert_eq!(b.seal_faces, 4);
}

/// A preload above the pressure force keeps the plate down; the closed
/// seal lets no gas out (the vents see nothing leave), as a wall would.
#[test]
fn closed_seal_holds_the_box() {
    let t = text(10).replace(
        "preload = 2.5e4              # N per metre at the seat",
        "preload = 1.0e5",
    );
    let rep = run_case(&t, "closed");
    let b = body(&rep);
    assert_eq!(b.mode, "seated", "{b:?}");
    assert_eq!(b.lift, 0.0);
    let s = &rep.solves[0];
    let out: f64 = s
        .boundaries
        .iter()
        .filter(|x| ["open_left", "open_right", "ymax"].contains(&x.name.as_str()))
        .map(|x| x.mass_flow.abs())
        .sum();
    assert!(out < 1e-9, "gas left a sealed box: {out} kg/s");
}

/// The settings of a body that moves the mesh are checked (MOV010).
#[test]
fn moving_body_settings_are_checked() {
    let base = text(2);
    for (name, from, to, says) in [
        (
            "unknown_body",
            "body = \"relief_plate\"",
            "body = \"other\"",
            "other",
        ),
        (
            "seal_misses",
            "lower = [0.5499, 0.85, -1.0]\nupper = [0.5501, 0.851, 1.0]",
            "lower = [5.0, 5.0, -1.0]\nupper = [5.1, 5.1, 1.0]",
            "no interior face",
        ),
        (
            "block_without_grid",
            "body = \"relief_plate\"",
            "body = \"relief_plate\"\ngrid = \"block\"",
            "needs a [mesh.block] table",
        ),
    ] {
        assert!(base.contains(from), "{name}: `{from}` not in the case");
        let (code, msg) = refused(&base.replacen(from, to, 1), name);
        assert_eq!(code, "MOV010", "{name}: {msg}");
        assert!(msg.contains(says), "{name}: {msg}");
    }
    // the fluid it moves outweighs the plate
    let light = base.replace("mass = 20.0", "mass = 0.1");
    assert!(light != base, "mass key not found");
    let (code, msg) = refused(&light, "light");
    assert_eq!(code, "MOV010", "{msg}");
    assert!(msg.contains("added mass"), "{msg}");
}

/// A run interrupted after 5 steps and continued from its restart file
/// ends bitwise as the run without the interruption: the file carries the
/// body's state (lift, velocity, mode, ledger) and the force of its last
/// step.
#[cfg(feature = "hdf5")]
#[test]
fn moving_body_restart_continues_bit_identically() {
    use foehncraft_flow::restart;
    let base = text(10) + "\n[run]\nrestart_at = [5]\n";
    let (da, db) = (dir("restart_full"), dir("restart_cont"));
    let full = run(&parse(&base), "valve", &da, |_| {}).unwrap();
    let from = da.join("restart_000005.h5");
    let g = restart::read(&from)
        .unwrap()
        .geometry
        .expect("the nodes in the file");
    assert!(g.body.is_some(), "the body's state in the file");
    let cont = base.replace(
        "restart_at = [5]",
        &format!("restart = '{}'", from.display()),
    );
    let rep = run(&parse(&cont), "valve", &db, |_| {}).unwrap();
    assert!(
        std::fs::read(da.join("restart.h5")).unwrap()
            == std::fs::read(db.join("restart.h5")).unwrap(),
        "restart.h5 of the continued run differs"
    );
    let (a, b) = (body(&full), body(&rep));
    assert_eq!(a.lift.to_bits(), b.lift.to_bits());
    assert_eq!(a.velocity.to_bits(), b.velocity.to_bits());
    let _ = std::fs::remove_dir_all(&da);
    let _ = std::fs::remove_dir_all(&db);
}
