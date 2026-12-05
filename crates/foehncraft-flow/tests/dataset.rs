//! Training-data export (D106): a run as one learning sample.

#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::{dataset, diag};
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_dataset_{name}_{}", std::process::id()))
}

/// The cavity of the session example, 30 iterations, with its fields file.
fn cavity_run(name: &str) -> PathBuf {
    let file = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow/session_cavity_teacher.toml");
    let sets: Vec<String> = ["solver.max_iterations=30", "output.vtkhdf=true"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let case = FlowCase::from_file_with(&file, &sets).unwrap();
    let dir = out(name);
    run(&case, "cavity", &dir, |_| {}).unwrap();
    dir
}

#[test]
fn a_run_becomes_a_graph_sample() {
    let dir = cavity_run("graph");
    let src = dir.join("fields.vtkhdf");
    let file = dir.join("sample.h5");
    // the provenance comes from the result.json the engine writes beside
    // the fields (the library run writes none)
    std::fs::write(
        dir.join("result.json"),
        r#"{"case": "cavity.toml", "status": "finished", "provenance": {"case_hash": "abc", "commit": "c0ffee"}}"#,
    )
    .unwrap();
    let r = dataset::export(&src, &file, &[], Some(0)).unwrap();
    assert_eq!(r.cells, 48 * 48);
    // a 48 x 48 x 1 grid: 2 * 48 * 47 interior faces
    assert_eq!(r.interior_faces, 2 * 48 * 47);
    assert!(r.fields.iter().any(|(n, w)| n == "velocity" && *w == 3));
    assert_eq!(r.provenance.as_ref().unwrap()["case_hash"], "abc");

    let h = foehncraft_mesh::vtkhdf::hdf5_file().open(&file).unwrap();
    let owner: Vec<u32> = h.dataset("graph/owner").unwrap().read_raw().unwrap();
    let neigh: Vec<u32> = h.dataset("graph/neighbour").unwrap().read_raw().unwrap();
    let area: Vec<f64> = h.dataset("graph/face_area").unwrap().read_raw().unwrap();
    let bowner: Vec<u32> = h.dataset("boundary/owner").unwrap().read_raw().unwrap();
    let barea: Vec<f64> = h.dataset("boundary/face_area").unwrap().read_raw().unwrap();
    let vel = h.dataset("fields/velocity").unwrap();
    assert_eq!(vel.shape(), vec![r.cells, 3]);
    // the area vectors close every cell: the graph and the boundary faces
    // together are the whole mesh
    let mut sum = vec![[0.0f64; 3]; r.cells];
    for (f, (&o, &n)) in owner.iter().zip(&neigh).enumerate() {
        assert!((o as usize) < r.cells && (n as usize) < r.cells);
        for d in 0..3 {
            sum[o as usize][d] += area[3 * f + d];
            sum[n as usize][d] -= area[3 * f + d];
        }
    }
    for (f, &o) in bowner.iter().enumerate() {
        for d in 0..3 {
            sum[o as usize][d] += barea[3 * f + d];
        }
    }
    let worst = sum.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(worst < 1e-14, "cells do not close: {worst:e}");
    // the velocity equals the components of the fields file
    let u: Vec<f64> = vel.read_raw().unwrap();
    let ux = &foehncraft_mesh::format::vtkhdf::read_cell_fields(&src, &["velocity_x"]).unwrap()[0];
    assert!(
        ux.iter()
            .enumerate()
            .all(|(c, v)| v.to_bits() == u[3 * c].to_bits())
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_fields_are_refused() {
    let dir = cavity_run("refused");
    let e = dataset::export(
        &dir.join("fields.vtkhdf"),
        &dir.join("x.h5"),
        &["vorticity".to_string()],
        None,
    )
    .expect_err("refused");
    assert_eq!(diag::of_error(&e).code, "DATA001");
    let e = dataset::export(&dir.join("none.vtkhdf"), &dir.join("x.h5"), &[], None)
        .expect_err("refused");
    assert_eq!(diag::of_error(&e).code, "DATA001");
    let _ = std::fs::remove_dir_all(&dir);
}
