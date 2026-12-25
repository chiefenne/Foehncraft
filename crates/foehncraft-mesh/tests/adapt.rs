//! Refinement steered by a result file, `[mesh.refine]` (L14 on the kernel
//! of L13 stage 2f): the right cells are halved, two quantities share the
//! volume, `keep` holds, a result on another mesh steers as well, and bad
//! settings are refused.
#![cfg(feature = "hdf5")]

use foehncraft_mesh::adapt::{RefineError, RefineSection};
use foehncraft_mesh::case::{MeshSection, ReadError, build_mesh};
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::vtkhdf::{CellField, write};
use foehncraft_mesh::{Geometry, Mesh};
use std::path::{Path, PathBuf};

const N: usize = 10;

fn box_of(n: usize, dim: u8) -> BoxSpec {
    let mut s = BoxSpec::new(Kind::Hex, dim, [n, n, n]);
    s.lower = [0.0; 3];
    s.upper = [1.0, 1.0, if dim == 2 { 0.1 } else { 1.0 }];
    s
}

/// A result file on `spec`: `p` = x² / 2, so that its gradient is largest
/// at x = 1, and `k` = y.
fn result(name: &str, spec: &BoxSpec) -> PathBuf {
    let mesh = spec.generate().unwrap();
    let g = Geometry::compute(&mesh);
    let of = |f: &dyn Fn([f64; 3]) -> f64| -> Vec<f64> {
        g.cell_centroid.iter().map(|&x| f(x)).collect()
    };
    let (p, k) = (of(&|x| 0.5 * x[0] * x[0]), of(&|x| x[1]));
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("adapt");
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join(format!("{name}.vtkhdf"));
    let field = |name, values| CellField { name, values };
    write(&file, &mesh, &[field("p", &p), field("k", &k)]).unwrap();
    file
}

fn section(spec: BoxSpec, result: PathBuf, by: &[&str], share: f64) -> MeshSection {
    MeshSection {
        generate: Some(spec),
        refine: Some(RefineSection {
            result,
            by: by.iter().map(|q| q.to_string()).collect(),
            share,
            levels: 1,
            keep_height: Vec::new(),
            keep: Default::default(),
        }),
        ..Default::default()
    }
}

/// The mesh of a section, checked: closed cells, the volume of the box.
fn refined(s: &MeshSection) -> (Mesh, Geometry) {
    let (m, _, _) = build_mesh(s).unwrap();
    m.validate().unwrap();
    let g = Geometry::compute(&m);
    let whole = s.generate.as_ref().unwrap().upper[2];
    assert!((g.cell_volume.iter().sum::<f64>() - whole).abs() < 1e-12);
    (m, g)
}

/// The centres of the cells smaller than an input cell.
fn halved(g: &Geometry, input: f64) -> Vec<[f64; 3]> {
    (g.cell_volume.iter().zip(&g.cell_centroid))
        .filter(|(v, _)| **v < 0.9 * input)
        .map(|(_, &x)| x)
        .collect()
}

/// A tenth of a box of 10 layers is one layer: the last one in x for the
/// gradient of p, the last one in y for k.
#[test]
fn each_quantity_halves_its_layer() {
    let file = result("single", &box_of(N, 3));
    for (by, axis) in [("grad(p)", 0), ("k", 1)] {
        let (m, g) = refined(&section(box_of(N, 3), file.clone(), &[by], 0.1));
        // the gradient by least squares is one-sided in the first and last layer:
        // x² / 2 gives 0.9 there and 0.85 in the layer before
        let small = halved(&g, 1e-3);
        assert_eq!(small.len(), 8 * N * N, "{by}");
        assert!(small.iter().all(|x| x[axis] > 0.9), "{by}");
        assert_eq!(m.n_cells, N * N * N + 7 * N * N, "{by}");
    }
}

/// Two quantities share the volume: both layers are halved in part, the
/// volume is that of `share`, whatever the units of the quantities.
#[test]
fn two_quantities_share_the_volume() {
    let file = result("both", &box_of(N, 3));
    let (_, g) = refined(&section(box_of(N, 3), file, &["grad(p)", "k"], 0.1));
    let small = halved(&g, 1e-3);
    assert_eq!(small.len(), 8 * N * N);
    let (x, y) = (
        small.iter().filter(|x| x[0] > 0.9).count(),
        small.iter().filter(|x| x[1] > 0.9).count(),
    );
    assert!(x > 8 * N * N / 3 && y > 8 * N * N / 3, "{x} and {y}");
    assert!(small.iter().all(|x| x[0] > 0.9 || x[1] > 0.9));
}

/// `keep`: the cells on a boundary, and those closer than the distance.
#[test]
fn kept_cells_stay_whole() {
    let file = result("keep", &box_of(N, 3));
    let mut s = section(box_of(N, 3), file, &["k"], 0.1);
    let r = s.refine.as_mut().unwrap();
    r.keep.insert("ymax".into(), 0.0);
    // the centres at x = 0.05 and 0.15, not 0.25
    r.keep.insert("xmin".into(), 0.2);
    let (_, g) = refined(&s);
    let small = halved(&g, 1e-3);
    assert_eq!(small.len(), 8 * N * N);
    assert!(small.iter().all(|x| x[1] < 0.9 && x[1] > 0.7 && x[0] > 0.2));
}

/// `keep_height`: the cells on the walls are halved along the wall only, in
/// the corner of two walls along the corner only; the centres of the first
/// layer keep their distance from the wall.
#[test]
fn cells_on_walls_keep_their_height() {
    let file = result("height", &box_of(N, 3));
    let mut s = section(box_of(N, 3), file, &["k"], 0.3);
    s.refine.as_mut().unwrap().keep_height = vec!["ymax".into(), "zmin".into()];
    let (m, g) = refined(&s);
    // three layers in y; the last lies on ymax, one row of each on zmin
    let inside = 2 * N * (N - 1) * 8;
    let on_a_wall = (N * (N - 1) + 2 * N) * 4;
    let whole = 7 * N * N;
    assert_eq!(m.n_cells, whole + inside + on_a_wall + 2 * N);
    for (wall, axis, at) in [("ymax", 1, 1.0), ("zmin", 2, 0.0)] {
        for f in m.boundary(wall).unwrap().range() {
            let d = (g.cell_centroid[m.owner[f] as usize][axis] - at as f64).abs();
            assert!((d - 0.05).abs() < 1e-12, "{wall}: {d}");
        }
    }
    // twice as deep, and warped cells: still closed
    s.refine.as_mut().unwrap().levels = 3;
    s.generate.as_mut().unwrap().perturb = 0.2;
    refined(&s);
}

/// A result on a coarser and on a finer mesh marks the same layer, and the
/// better half of the volume is halved twice with two levels.
#[test]
fn another_mesh_steers_and_levels_nest() {
    for n in [5, 20] {
        let file = result(&format!("other{n}"), &box_of(n, 3));
        let (_, g) = refined(&section(box_of(N, 3), file, &["k"], 0.2));
        let small = halved(&g, 1e-3);
        assert_eq!(small.len(), 8 * 2 * N * N, "result on {n}^3");
        assert!(small.iter().all(|x| x[1] > 0.8), "result on {n}^3");
    }
    let file = result("levels", &box_of(N, 3));
    let mut s = section(box_of(N, 3), file, &["k"], 0.2);
    s.refine.as_mut().unwrap().levels = 2;
    let (_, g) = refined(&s);
    assert_eq!(halved(&g, 1e-3 / 8.0).len(), 64 * N * N);
}

/// A mesh one cell thick is halved in its plane.
#[test]
fn a_planar_mesh_stays_one_cell_thick() {
    let file = result("planar", &box_of(N, 2));
    let (m, g) = refined(&section(box_of(N, 2), file, &["grad(p)"], 0.1));
    assert_eq!(m.n_cells, N * N + 3 * N);
    assert!(g.cell_centroid.iter().all(|x| (x[2] - 0.05).abs() < 1e-12));
}

#[test]
fn bad_settings_are_refused() {
    let file = result("bad", &box_of(4, 3));
    let good = || section(box_of(4, 3), file.clone(), &["k"], 0.1);
    build_mesh(&good()).unwrap();
    type Change = fn(&mut MeshSection);
    let cases: [(&str, Change); 10] = [
        ("names no quantity", |s| {
            s.refine.as_mut().unwrap().by.clear()
        }),
        ("share", |s| s.refine.as_mut().unwrap().share = 0.0),
        ("share", |s| s.refine.as_mut().unwrap().share = f64::NAN),
        ("levels", |s| s.refine.as_mut().unwrap().levels = 7),
        ("the mesh has xmin", |s| {
            s.refine.as_mut().unwrap().keep.insert("wall".into(), 0.0);
        }),
        ("`keep_height` names", |s| {
            s.refine.as_mut().unwrap().keep_height.push("wall".into());
        }),
        ("distance", |s| {
            s.refine.as_mut().unwrap().keep.insert("xmin".into(), -1.0);
        }),
        ("no cell was refined", |s| {
            s.refine.as_mut().unwrap().keep.insert("xmin".into(), 9.0);
        }),
        ("not hexahedra", |s| {
            s.generate.as_mut().unwrap().kind = Kind::Tet;
        }),
        ("wedge", |s| {
            let g = s.generate.as_mut().unwrap();
            (g.dimension, g.wedge) = (2, Some(5.0));
        }),
    ];
    for (message, change) in cases {
        let mut s = good();
        change(&mut s);
        let e = build_mesh(&s).unwrap_err();
        assert!(e.chain().any(|c| c.is::<RefineError>()), "{message}: {e:#}");
        assert!(format!("{e:#}").contains(message), "{message}: {e:#}");
    }
    // the result: a missing field lists what there is, a missing file
    for (message, by, name) in [
        ("it has `k`", "epsilon", "bad"),
        ("none.vtkhdf", "k", "none"),
    ] {
        let s = section(
            box_of(4, 3),
            file.with_file_name(format!("{name}.vtkhdf")),
            &[by],
            0.1,
        );
        let e = build_mesh(&s).unwrap_err();
        assert!(e.chain().any(|c| c.is::<ReadError>()), "{message}: {e:#}");
        assert!(format!("{e:#}").contains(message), "{message}: {e:#}");
    }
}
