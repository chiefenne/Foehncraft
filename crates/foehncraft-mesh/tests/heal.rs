//! Broken surfaces: the made-up test set KoflCraft and MurmelCraft check
//! too, what FoehnCraft finds in each, and the repairs (`surface::heal`).

use foehncraft_mesh::format::stl::{self, Tagged, Triangle};
use foehncraft_mesh::surface::heal::{Broken, Repair, Sizes, items, to_stl};
use foehncraft_mesh::surface::{Surface, check};
use mesh_features::fixtures;

/// The points and triangles of a fixture as one solid of an STL file.
fn file((points, triangles): &fixtures::Soup) -> Tagged {
    let triangles: Vec<Triangle> = (triangles.iter())
        .map(|t| t.map(|v| points[v as usize]))
        .collect();
    Tagged {
        tags: vec![0; triangles.len()],
        triangles,
        solids: vec!["body".into()],
    }
}

fn heal_codes(b: &Broken) -> Vec<&'static str> {
    let report = b.check(&Sizes::default()).unwrap();
    let mut codes: Vec<_> = items(&report).iter().map(|i| i.code()).collect();
    codes.sort_unstable();
    codes.dedup();
    codes
}

/// Every broken file is seen by the solver's check, listed as the other two
/// programs list it, and a clean solid after the default repairs. The loose
/// piece alone is a solid too: two bodies.
#[test]
fn the_shared_test_set_is_found_and_mended() {
    let expect: &[(&str, &[&str], &[&str])] = &[
        ("box-with-hole", &["IMM002"], &["HEAL07"]),
        ("box-with-near-points", &["IMM002"], &["HEAL01"]),
        ("inward-box", &["IMM008"], &["HEAL06"]),
        ("box-with-flipped-triangle", &["IMM004"], &["HEAL05"]),
        (
            "box-with-fin",
            &["IMM002", "IMM003"],
            &["HEAL08", "HEAL09", "HEAL10"],
        ),
        ("crossing-boxes", &["IMM005"], &["HEAL11", "HEAL12"]),
        ("box-with-duplicate", &["IMM003", "IMM007"], &["HEAL02"]),
        ("box-with-loose-piece", &[], &["HEAL11"]),
        ("box-with-wrong-cavity", &["IMM008"], &["HEAL06", "HEAL11"]),
        ("sphere-with-hole", &["IMM002"], &["HEAL07"]),
    ];
    let all = fixtures::all();
    for (name, imm, heal) in expect {
        let soup = &all.iter().find(|(n, _)| n == name).expect(name).1;
        let input = file(soup);
        let r = check(&Surface::new(&input.triangles));
        let mut codes: Vec<_> = r.findings.iter().map(|f| f.code).collect();
        codes.sort_unstable();
        assert_eq!(&codes, imm, "{name}");
        assert_eq!(r.clean(), imm.is_empty(), "{name}");
        let mut b = Broken::new(&input).unwrap();
        assert_eq!(&heal_codes(&b), heal, "{name}");
        b.all(&Sizes::default()).unwrap();
        assert!(!b.log().is_empty(), "{name}");
        // judged on the file as it is read again
        let read = stl::parse_tagged(to_stl(&b.surface()).as_bytes()).unwrap();
        let r = check(&Surface::new(&read.triangles));
        assert!(r.clean(), "{name}: {:?}", r.findings);
    }
}

/// A cavity wound like the outside is no cavity: the winding number there
/// is 2, the solver takes it as solid, and only the total volume grows. The
/// check says so (it called the surface clean until 2026-12-26), and the
/// safe repairs make it a cavity.
#[test]
fn a_cavity_wound_like_the_outside_is_found_and_turned() {
    let input = file(&fixtures::box_with_wrong_cavity());
    let s = Surface::new(&input.triangles);
    let middle = [0.5; 3];
    assert!((s.winding_number(middle) - 2.0).abs() < 1e-9);
    assert!(s.inside(middle));
    let r = check(&s);
    assert!(r.closed && r.volume > 0.0 && r.inward_shells == 1);
    assert!(!r.clean());
    let mut b = Broken::new(&input).unwrap();
    b.safe(&Sizes::default()).unwrap();
    let s = Surface::new(&b.surface().triangles);
    assert!(check(&s).clean());
    assert!(!s.inside(middle));
}

/// The patches of a body survive the repair: every triangle stays in its
/// solid, and a hole closed flat is a solid of its own.
#[test]
fn a_repair_keeps_the_solids_of_the_file() {
    let mut input = file(&fixtures::box_with_hole());
    input.solids = vec!["floor".into(), "walls".into()];
    for (tag, t) in input.tags.iter_mut().zip(&input.triangles) {
        *tag = u32::from(t.iter().any(|p| p[2] > 0.0));
    }
    let mut b = Broken::new(&input).unwrap();
    b.all(&Sizes::default()).unwrap();
    let read = stl::parse_tagged(to_stl(&b.surface()).as_bytes()).unwrap();
    assert_eq!(read.solids, ["floor", "walls", "opening"]);
    for (t, &tag) in read.triangles.iter().zip(&read.tags) {
        let lid = t.iter().all(|p| p[2] == 1.0);
        let floor = t.iter().all(|p| p[2] == 0.0);
        assert_eq!(tag, if lid { 2 } else { u32::from(!floor) });
    }
    // of a binary file the attributes are the patches
    input.solids.clear();
    let named = Broken::new(&input).unwrap().surface();
    assert_eq!(named.solids, ["tag_0", "tag_1"]);
}

/// Chosen items get the chosen repair; a wrong choice is refused and says
/// why.
#[test]
fn one_repair_on_chosen_items() {
    let input = file(&fixtures::box_with_loose_piece());
    let sizes = Sizes::default();
    let mut b = Broken::new(&input).unwrap();
    let number = b.check(&sizes).unwrap().loose_pieces[0].number;
    assert!(b.apply(&[number], Some(Repair::Flip), &sizes).is_err());
    assert!(b.apply(&[number + 100], None, &sizes).is_err());
    b.apply(&[number], Some(Repair::Keep), &sizes).unwrap();
    assert_eq!(b.surface().triangles.len(), 24);
    b.apply(&[number], None, &sizes).unwrap();
    assert_eq!(b.surface().triangles.len(), 12);
}
