//! The tables of a run are written as it goes (D425 part 2): steady
//! `residuals.csv` grows with every log line, and a restarted steady run
//! continues it without repeating rows or the header, to the same bytes as
//! an unbroken run.
#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_stream_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn cavity(extra: &str) -> FlowCase {
    FlowCase::from_toml(
        &format!(
            r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.05]
cells = [16, 16, 1]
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
[solver]
tolerance = 1e-14
log_every = 5
[output]
vtkhdf = false
wall_csv = false
{extra}
"#
        ),
        Path::new("."),
    )
    .unwrap()
}

fn data_rows(text: &str) -> usize {
    text.lines().filter(|l| !l.starts_with('#')).count() - 1
}

#[test]
fn steady_residuals_grow_during_the_run() {
    let d = out("grow");
    let mut c = cavity("");
    c.solver.max_iterations = 40;
    let file = d.join("residuals.csv");
    let mut seen = Vec::new();
    run(&c, "cavity", &d, |_| {
        if let Ok(t) = std::fs::read_to_string(&file) {
            seen.push(data_rows(&t));
        }
    })
    .unwrap();
    // the rows were there before the end, more with every log line
    let distinct: std::collections::BTreeSet<usize> = seen.iter().copied().collect();
    assert!(distinct.len() >= 5, "{seen:?}");
    assert!(distinct.iter().any(|&n| n > 0 && n < 40), "{seen:?}");
    let t = std::fs::read_to_string(&file).unwrap();
    assert_eq!(data_rows(&t), 40);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_restarted_steady_run_continues_its_tables() {
    let whole = out("whole");
    let mut c = cavity("");
    c.solver.max_iterations = 40;
    run(&c, "cavity", &whole, |_| {}).unwrap();
    let parts = out("parts");
    let mut a = cavity("");
    a.solver.max_iterations = 20;
    a.run.restart_final = true;
    run(&a, "cavity", &parts, |_| {}).unwrap();
    let mut b = cavity("");
    b.solver.max_iterations = 40;
    b.run.restart = Some(parts.join("restart.h5"));
    run(&b, "cavity", &parts, |_| {}).unwrap();
    let w = std::fs::read_to_string(whole.join("residuals.csv")).unwrap();
    let p = std::fs::read_to_string(parts.join("residuals.csv")).unwrap();
    assert_eq!(p.matches("# format = ").count(), 1);
    assert_eq!(data_rows(&p), 40);
    assert_eq!(w, p);
    let _ = std::fs::remove_dir_all(&whole);
    let _ = std::fs::remove_dir_all(&parts);
}
