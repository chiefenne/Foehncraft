//! The stepping API (D105): a flow session advances, reads and sets fields,
//! and continues bit-identically from an in-memory snapshot.

use foehncraft_flow::case::FlowCase;
use foehncraft_flow::diag;
use foehncraft_flow::session::Session;
use std::collections::BTreeMap;
use std::path::Path;

/// The lid-driven cavity on a 12 x 12 hex mesh; `extra` adds tables.
fn cavity(extra: &str) -> FlowCase {
    let text = format!(
        r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [12, 12, 1]
[fluid]
viscosity = 0.01
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[output]
vtkhdf = false
wall_csv = false
{extra}
"#
    );
    FlowCase::from_toml(&text, Path::new(".")).unwrap()
}

fn open(case: &FlowCase) -> Session {
    Session::open(case, &mut |_| {}).unwrap()
}

fn code(e: &anyhow::Error) -> String {
    diag::of_error(e).code.to_string()
}

fn all(s: &mut Session) -> BTreeMap<String, Vec<f64>> {
    s.get(&[]).unwrap()
}

/// Snapshot, advance, restore, advance again: the same bits (D31).
fn snapshot_contract(case: &FlowCase, first: usize, more: usize) {
    let mut s = open(case);
    s.advance(first, None).unwrap();
    s.snapshot("a").unwrap();
    let at = s.position();
    s.advance(more, None).unwrap();
    let once = all(&mut s);
    s.restore("a").unwrap();
    assert_eq!(s.position(), at);
    s.advance(more, None).unwrap();
    let again = all(&mut s);
    for (name, v) in &once {
        let w = &again[name];
        assert!(
            v.iter().zip(w).all(|(a, b)| a.to_bits() == b.to_bits()),
            "field {name} differs after the restore"
        );
    }
    // a session that never stopped gives the same bits too
    let mut t = open(case);
    t.advance(first + more, None).unwrap();
    let straight = all(&mut t);
    for (name, v) in &once {
        assert!(
            v.iter()
                .zip(&straight[name])
                .all(|(a, b)| a.to_bits() == b.to_bits()),
            "field {name} differs from the run without a snapshot"
        );
    }
}

#[test]
fn steady_snapshot_continues_bit_identically() {
    snapshot_contract(&cavity("[solver]\namg_rebuild = 4"), 7, 9);
}

#[test]
fn transient_snapshot_continues_bit_identically() {
    let case = cavity("[time]\nscheme = \"bdf2\"\ntime_step = 0.02\nsteps = 100");
    snapshot_contract(&case, 3, 4);
    let mut s = open(&case);
    assert!(s.transient());
    let rows = s.advance(2, None).unwrap();
    assert_eq!(rows.len(), 2);
    assert!((s.time().unwrap() - 0.04).abs() < 1e-12);
    s.advance(1, Some(0.01)).unwrap();
    assert!((s.time().unwrap() - 0.05).abs() < 1e-12);
}

#[test]
fn fields_read_and_set() {
    let mut s = open(&cavity(""));
    let names: Vec<String> = s.fields().unwrap().into_iter().map(|f| f.name).collect();
    for n in [
        "velocity_x",
        "velocity_y",
        "velocity_z",
        "pressure",
        "x",
        "volume",
    ] {
        assert!(names.iter().any(|m| m == n), "{n} missing in {names:?}");
    }
    s.advance(20, None).unwrap();
    let a = all(&mut s);
    // a second session started from the fields of the first
    let mut t = open(&cavity(""));
    let mut set = BTreeMap::new();
    for n in ["velocity_x", "velocity_y", "velocity_z", "pressure"] {
        set.insert(n.to_string(), a[n].clone());
    }
    t.set(&set).unwrap();
    let b = t.get(&["velocity_x".to_string()]).unwrap();
    assert_eq!(b["velocity_x"], a["velocity_x"]);
    // it continues from there: its first residual is far below that of a
    // fresh start
    let fresh = open(&cavity("")).advance(1, None).unwrap()[0].momentum[0];
    let warm = t.advance(1, None).unwrap()[0].momentum[0];
    assert!(warm < 0.5 * fresh, "warm {warm:e} vs fresh {fresh:e}");
    // errors with their codes
    let mut bad = BTreeMap::new();
    bad.insert("velocity_x".to_string(), vec![0.0; 3]);
    assert_eq!(code(&t.set(&bad).unwrap_err()), "SES003");
    bad.clear();
    bad.insert("volume".to_string(), vec![1.0; t.cells()]);
    assert_eq!(code(&t.set(&bad).unwrap_err()), "SES003");
    assert_eq!(
        code(&t.get(&["nonsense".to_string()]).unwrap_err()),
        "SES003"
    );
    assert_eq!(code(&t.restore("none").unwrap_err()), "SES004");
}

#[test]
fn unsupported_cases_are_refused() {
    let case = cavity("[verification]\nlevels = [0, 1]");
    let e = Session::open(&case, &mut |_| {}).err().unwrap();
    assert_eq!(code(&e), "SES001");
}
