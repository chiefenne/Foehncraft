//! The surface of a body from an STL, a surface file of MurmelCraft and a
//! STEP file (D589): the same triangles and patch names whatever the file,
//! the unit, and damaged files.

use foehncraft_mesh::surface::file::{Resolution, Source, read};
use foehncraft_mesh::surface::{Surface, check};
use std::path::{Path, PathBuf};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/surface")
        .join(name)
}

#[cfg(feature = "hdf5")]
fn example(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow")
        .join(name)
}

/// MurmelCraft's surface file holds the triangles and the patches of the STL
/// it was made from, and neither states a unit: millimetres by default.
#[cfg(feature = "hdf5")]
#[test]
fn a_surface_file_is_its_stl_with_the_patches() {
    let stl = read(
        &example("immersed_blown_cylinder.stl"),
        None,
        Resolution::Fine,
    )
    .unwrap();
    let file = read(&data("blown_cylinder.vtkhdf"), None, Resolution::Fine).unwrap();
    assert_eq!((stl.source, stl.scale), (Source::Stl, 1e-3));
    assert_eq!((file.source, file.scale), (Source::SurfaceFile, 1e-3));
    assert_eq!(file.tagged.triangles.len(), 480);
    for (a, b) in stl.tagged.triangles.iter().zip(&file.tagged.triangles) {
        for (p, q) in a.iter().flatten().zip(b.iter().flatten()) {
            assert!((p - q).abs() < 1e-7, "{p} {q}");
        }
    }
    // the patches in the order of their names
    let names = |t: &foehncraft_mesh::format::stl::Tagged| -> Vec<String> {
        t.tags
            .iter()
            .map(|&k| t.solids[k as usize].clone())
            .collect()
    };
    assert_eq!(names(&stl.tagged), names(&file.tagged));
    // a scale is taken instead of the default
    let metres = read(&data("blown_cylinder.vtkhdf"), Some(1.0), Resolution::Fine)
        .unwrap()
        .into_metres();
    assert_eq!(metres.triangles, file.tagged.triangles);
}

/// A surface file that MurmelCraft made from a STEP file is in metres and
/// says so: the same body as the STEP file, without a scale.
#[cfg(feature = "hdf5")]
#[test]
fn a_surface_file_of_a_step_file_is_in_metres() {
    let step = read(&data("sphere.step"), None, Resolution::Coarse).unwrap();
    let file = read(&data("sphere_of_step.vtkhdf"), None, Resolution::Fine).unwrap();
    assert_eq!((file.source, file.scale), (Source::SurfaceFile, 1.0));
    // the same points and the same volume, not the same triangles: the file
    // was written on Linux, and on Windows the last digit of a sine splits
    // one flat quad along its other diagonal
    let (a, b) = (&step.tagged.triangles, &file.tagged.triangles);
    assert_eq!(a.len(), b.len());
    let far = |p: &[f64; 3], q: &[f64; 3]| (0..3).any(|k| (p[k] - q[k]).abs() > 1e-15);
    for (from, to) in [(a, b), (b, a)] {
        for p in from.iter().flatten() {
            assert!(!to.iter().flatten().all(|q| far(p, q)), "{p:?} is missing");
        }
    }
    let volume = [step, file].map(|f| check(&f.into_surface()).volume);
    assert!(
        (volume[0] / volume[1] - 1.0).abs() < 1e-12,
        "volumes {volume:?}"
    );
}

/// The unit that a surface file states (`length_unit`, chosen in MurmelCraft)
/// is taken, also over the STEP file it came from; a scale still wins, and a
/// unit nobody knows is refused, not guessed.
#[cfg(feature = "hdf5")]
#[test]
fn a_surface_file_states_its_unit() {
    let path = std::env::temp_dir().join(format!("foehncraft_unit_{}.vtkhdf", std::process::id()));
    let with = |from: &str, unit: &str| {
        std::fs::copy(data(from), &path).unwrap();
        let file = foehncraft_mesh::vtkhdf::hdf5_file().open_rw(&path).unwrap();
        let text: hdf5_metno::types::VarLenUnicode = unit.parse().unwrap();
        (file.group("VTKHDF").unwrap())
            .new_attr::<hdf5_metno::types::VarLenUnicode>()
            .create("length_unit")
            .unwrap()
            .write_scalar(&text)
            .unwrap();
        drop(file);
        read(&path, None, Resolution::Fine).map(|f| f.scale)
    };
    for (unit, metres) in [("mm", 1e-3), ("cm", 1e-2), ("m", 1.0), ("in", 0.0254)] {
        assert_eq!(with("blown_cylinder.vtkhdf", unit), Ok(metres), "{unit}");
    }
    let own = read(&path, Some(2.0), Resolution::Fine).unwrap();
    assert_eq!(own.scale, 2.0);
    assert_eq!(with("sphere_of_step.vtkhdf", "mm"), Ok(1e-3));
    let e = with("blown_cylinder.vtkhdf", "furlong").unwrap_err();
    assert!(e.contains("furlong"), "{e}");
    let _ = std::fs::remove_file(&path);
}

/// The feature lines of a surface file 1.1 stand before the triangles in its
/// cell arrays: the triangles still get their own patches.
#[cfg(feature = "hdf5")]
#[test]
fn feature_lines_do_not_shift_the_patches() {
    let f = read(&data("chamfered_box_lines.vtkhdf"), None, Resolution::Fine).unwrap();
    let t = &f.tagged;
    assert_eq!(t.tags.len(), t.triangles.len());
    assert!(!t.solids.is_empty() && t.solids.iter().all(|s| !s.is_empty()));
    let report = check(&f.into_surface());
    assert!(report.clean(), "{:?}", report.findings);
}

/// A STEP file states its unit, and its triangles approach the volume of the
/// exact faces; a cavity is hollow.
#[test]
fn a_step_file_keeps_its_unit_and_its_volume() {
    let exact = 61_855.339_415e-9;
    let mut last = f64::INFINITY;
    for r in [Resolution::Coarse, Resolution::Normal, Resolution::Fine] {
        let f = read(&data("box_with_bubble.step"), None, r).unwrap();
        assert_eq!((f.source, f.scale), (Source::Step, 1.0));
        let s: Surface = f.into_surface();
        let report = check(&s);
        assert!(report.clean(), "{r:?}: {:?}", report.findings);
        assert_eq!(report.components, 2);
        let error = (report.volume / exact - 1.0).abs();
        assert!(error < last, "{r:?}: {error} after {last}");
        last = error;
        // the middle of the bubble is outside, the corner of the box inside
        let (lo, hi) = s.bounding_box();
        assert!((hi[0] - lo[0]) < 0.1, "metres: {lo:?} {hi:?}");
        assert!(s.inside([0, 1, 2].map(|k| lo[k] + 1e-3 * (hi[k] - lo[k]))));
    }
    assert!(last < 2e-4, "fine: {last}");
    // a factor on top
    let twice = read(&data("sphere.step"), Some(2.0), Resolution::Fine)
        .unwrap()
        .into_surface();
    let r = twice.bounding_box().1[0];
    assert!((r - 0.02).abs() < 1e-5, "{r}");
}

/// Damaged STEP files end in an error or in triangles that are numbers,
/// never in a panic.
#[test]
fn damaged_step_files_are_refused() {
    let path = std::env::temp_dir().join(format!("foehncraft_step_{}", std::process::id()));
    let (mut read_all, mut errors) = (0, 0);
    for name in ["sphere.step", "box_with_bubble.step"] {
        for (what, bytes) in crate::broken_inputs::mutations(&std::fs::read(data(name)).unwrap()) {
            std::fs::write(&path, bytes).unwrap();
            match std::panic::catch_unwind(|| read(&path, None, Resolution::Coarse)) {
                Ok(Ok(f)) => {
                    let mut numbers = f.tagged.triangles.iter().flatten().flatten();
                    assert!(numbers.all(|x| x.is_finite()), "{name}, {what}");
                    read_all += 1;
                }
                Ok(Err(_)) => errors += 1,
                Err(_) => panic!("{name}, {what}: the reader panicked"),
            }
        }
    }
    let _ = std::fs::remove_file(&path);
    assert!(errors > 100, "{errors} refused, {read_all} read");
    let missing = read(Path::new("no_such_file.step"), None, Resolution::Fine).unwrap_err();
    assert!(missing.contains("no_such_file.step"), "{missing}");
    let scale = read(&data("sphere.step"), Some(0.0), Resolution::Fine).unwrap_err();
    assert!(scale.contains("positive"), "{scale}");
}

/// Wrong counts, offsets, point and patch numbers of a surface file are
/// named, and so is a cut-off file. (Damage inside the HDF5 container
/// itself is the library's to refuse; bytes shifted in its string heap can keep
/// the C library in an endless loop.)
#[cfg(feature = "hdf5")]
#[test]
fn damaged_surface_files_are_refused() {
    let path = std::env::temp_dir().join(format!("foehncraft_surf_{}.vtkhdf", std::process::id()));
    let good = std::fs::read(data("chamfered_box_lines.vtkhdf")).unwrap();
    let mut errors = 0;
    for set in [
        "NumberOfPoints",
        "Lines/NumberOfCells",
        "Polygons/NumberOfCells",
        "Polygons/Offsets",
        "Polygons/Connectivity",
        "CellData/patch",
    ] {
        for bad in [-2_i64, 0, 1 << 20, 1 << 40] {
            std::fs::write(&path, &good).unwrap();
            let file = foehncraft_mesh::vtkhdf::hdf5_file().open_rw(&path).unwrap();
            let d = file.dataset(&format!("VTKHDF/{set}")).unwrap();
            let mut v: Vec<i64> = d.read_raw().unwrap();
            let last = v.len() - 1;
            v[last] = bad;
            // (a patch number of 32 bits holds what fits)
            let written = d.write_raw(&v);
            drop((d, file));
            if written.is_err() {
                continue;
            }
            match read(&path, None, Resolution::Fine) {
                Ok(f) => {
                    let t = f.tagged;
                    assert!(t.tags.iter().all(|&k| (k as usize) < t.solids.len()));
                    assert!(bad == 0, "{set} = {bad} was read");
                }
                Err(e) => {
                    assert!(!e.is_empty());
                    errors += 1;
                }
            }
        }
    }
    for part in 1..8 {
        std::fs::write(&path, &good[..good.len() * part / 8]).unwrap();
        assert!(read(&path, None, Resolution::Fine).is_err(), "{part}/8");
    }
    let _ = std::fs::remove_file(&path);
    assert!(errors >= 15, "{errors}");
}
