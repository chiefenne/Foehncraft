//! The motion bundle of the mesher in the solver (engine stage EN0, L55,
//! D404, D405): the replay of a bundle without flow with its twelve
//! checks (among them the device's geometry against the host's, bit for
//! bit) on every cell type; a run moved by the bundle against the same
//! run moved by an expression; and the refusals ENG001, MOV001, MOV006 and
//! MOV007.
//!
//! The bundles of the mesher itself (KoflCraft, stage KE0) are not in this
//! repository; the bundles here are the fixtures of `foehn motion example`
//! ([`foehncraft_flow::bundle_example`]).

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn cases() -> PathBuf {
    root().join("examples/cases/flow")
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn scratch(tag: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("engine-bundle-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The code and message a case text is refused with, at reading or in the
/// run.
fn refused(text: &str, name: &str) -> (String, String) {
    let dir = scratch(&format!("refused-{name}"));
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, name, &dir, |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("{name}: the case was accepted"),
        },
    };
    let _ = std::fs::remove_dir_all(&dir);
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

/// The text of engine_piston_bundle.toml with the bundle directory `dir`
/// (a literal TOML string, so that the path needs no escapes).
fn with_bundle(dir: &Path) -> String {
    let t = text("engine_piston_bundle.toml");
    let old = "bundle = \"../../bundles/piston_box\"";
    assert!(t.contains(old), "the case no longer names its bundle so");
    t.replace(old, &format!("bundle = '{}'", dir.display()))
}

#[cfg(feature = "hdf5")]
mod with_meshes {
    use super::*;
    use foehncraft_flow::bundle::{Bundle, INDEX};
    use foehncraft_flow::bundle_example::{ExampleSpec, write};
    use foehncraft_flow::case::FlowReport;
    use foehncraft_flow::replay::{self, Options, Report};
    use foehncraft_mesh::generate::Kind;
    use serde_json::{Value, json};

    const R_GAS: f64 = 8.314462618 / 0.0289647;
    const CP: f64 = 1005.0;
    const P_OP: f64 = 101_325.0;
    /// The chamber of the example bundle at the bottom dead centre (m³):
    /// 86 mm × 86 mm, 86 mm stroke, compression ratio 10.
    const V0: f64 = 0.086 * 0.086 * (0.086 * 10.0 / 9.0);

    fn run_case(text: &str, name: &str) -> FlowReport {
        let case = FlowCase::from_toml(text, &cases()).unwrap();
        let dir = scratch(&format!("run-{name}"));
        let rep = run(&case, name, &dir, |_| {}).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        rep
    }

    fn replayed(dir: &Path, step: f64) -> Report {
        replay::run(
            &Options {
                bundle: dir.to_path_buf(),
                step,
                check_host: true,
                ..Options::default()
            },
            &mut |_| {},
        )
        .unwrap()
    }

    fn check<'a>(rep: &'a Report, name: &str) -> &'a replay::Check {
        rep.checks
            .iter()
            .find(|c| c.name == name)
            .unwrap_or_else(|| panic!("no check `{name}`"))
    }

    /// Every check of the replay passed, the space conservation law holds
    /// to round-off and the device's geometry is the host's bit for bit.
    fn passed(rep: &Report, label: &str) {
        for c in &rep.checks {
            assert!(c.passed, "{label}: check {} failed: {}", c.name, c.detail);
        }
        assert!(rep.passed, "{label}");
        assert_eq!(rep.checks.len(), 12, "{label}: the list of checks");
        assert_eq!(rep.device, "cpu", "{label}");
        let n = rep.rows.len();
        assert!(n > 10, "{label}: only {n} angles");
        let gcl = check(rep, "space_conservation");
        assert_eq!(gcl.count, n, "{label}");
        assert!(gcl.worst < 1e-12, "{label}: closure {:e}", gcl.worst);
        let host = check(rep, "device_against_host");
        assert_eq!(host.count, n, "{label}: host check at every angle");
        assert_eq!(host.worst, 0.0, "{label}: values that differ from the host");
        let v = check(rep, "expected_domain_volume");
        assert!(v.count > 0, "{label}: no expected volume was compared");
        assert!(v.worst < 1e-12, "{label}: expected volume {:e}", v.worst);
        for name in [
            "certificate_domain_volume",
            "certificate_min_volume_ratio",
            "certificate_max_non_orthogonality_deg",
            "certificate_max_aspect_ratio",
        ] {
            assert!(
                check(rep, name).count > 0,
                "{label}: {name} compared nothing"
            );
        }
    }

    /// The committed example bundle (the chamber of the gallery entry
    /// `engine-motion-bundle`): its files have the digests of its index and
    /// the replay passes; the piston moves the chamber from the largest to
    /// a tenth of that volume.
    #[test]
    fn committed_example_bundle_replays() {
        let dir = root().join("examples/bundles/piston_box");
        let b = Bundle::open(&dir).unwrap();
        // without BLAKE3 the digests cannot be checked, which is a note
        let note = b.verify_files().unwrap();
        assert_eq!(note.is_some(), cfg!(not(feature = "blake3")));
        let rep = replayed(&dir, 15.0);
        passed(&rep, "piston_box");
        assert_eq!(rep.bodies, ["piston"]);
        assert_eq!(rep.epochs.len(), 1);
        assert_eq!(check(&rep, "event_domain_volume").count, 0);
        let (lo, hi) = rep.rows.iter().fold((f64::MAX, 0.0_f64), |a, r| {
            (a.0.min(r.domain_volume), a.1.max(r.domain_volume))
        });
        assert!((hi / V0 - 1.0).abs() < 1e-12, "largest volume {hi}");
        assert!((hi / lo / 10.0 - 1.0).abs() < 1e-12, "ratio {}", hi / lo);
    }

    /// Example bundles of every cell type of the test mesher, with
    /// perturbed nodes, pass the replay: the device moves the nodes and
    /// computes geometry and swept volumes as the host does, bit for bit,
    /// and the certificate the example tool wrote is met again.
    #[test]
    fn replay_passes_for_every_cell_type() {
        for kind in [Kind::Hex, Kind::Tet, Kind::Poly, Kind::Mixed] {
            let name = kind.name();
            let dir = scratch(&format!("kind-{name}"));
            let spec = ExampleSpec {
                kind,
                cells: [6, 4, 4],
                compression_ratio: 3.0,
                perturb: 0.15,
                ..ExampleSpec::default()
            };
            let files = write(&dir, &spec).unwrap();
            assert!(
                files.iter().any(|f| f.ends_with(INDEX)),
                "{name}: {files:?}"
            );
            let rep = replayed(&dir, 30.0);
            passed(&rep, name);
            let _ = std::fs::remove_dir_all(&dir);
        }
    }

    /// The committed example bundle as two epochs on the same mesh (0 to
    /// 300 and 300 to 720 degrees) with the two events between them; the
    /// certificate rows and the expected volumes are split at 300 degrees.
    fn two_epochs(tag: &str) -> PathBuf {
        let src = root().join("examples/bundles/piston_box");
        let dir = scratch(tag);
        std::fs::copy(src.join("epoch_000.vtkhdf"), dir.join("epoch_000.vtkhdf")).unwrap();
        let mut j: Value =
            serde_json::from_str(&std::fs::read_to_string(src.join(INDEX)).unwrap()).unwrap();
        let first = j["epochs"][0].clone();
        let (mut a, mut b) = (first.clone(), first);
        a["end"] = json!(300.0);
        a["valid_to"] = json!(300.0);
        b["index"] = json!(1);
        b["start"] = json!(300.0);
        b["valid_from"] = json!(300.0);
        // the stored mesh (the bottom dead centre) is inside the range of
        // the second epoch one turn of the crank later: s(540) = s(180)
        b["rest"] = json!(540.0);
        j["epochs"] = json!([a, b]);
        j["events"] = json!([
            {"index": 0, "theta": 300.0, "from": 0, "to": 1, "kind": "layers",
             "transfer": "transfer_000.h5"},
            {"index": 1, "theta": 720.0, "from": 1, "to": 0, "kind": "layers",
             "transfer": "transfer_001.h5"},
        ]);
        let rows = j["certificate"]["epochs"][0].clone();
        let theta: Vec<f64> = rows["theta"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        let part = |index: usize, keep: &dyn Fn(f64) -> bool| {
            let mut out = serde_json::Map::new();
            for (key, v) in rows.as_object().unwrap() {
                let v = match v.as_array() {
                    Some(list) => Value::Array(
                        list.iter()
                            .zip(&theta)
                            .filter(|(_, t)| keep(**t))
                            .map(|(x, _)| x.clone())
                            .collect(),
                    ),
                    None => v.clone(),
                };
                out.insert(key.clone(), v);
            }
            out.insert("index".into(), json!(index));
            Value::Object(out)
        };
        j["certificate"]["epochs"] = json!([part(0, &|t| t <= 300.0), part(1, &|t| t >= 300.0)]);
        let epoch: Vec<Value> = j["expected"]["domain_volume"]["theta"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| json!(if t.as_f64().unwrap() < 300.0 { 0 } else { 1 }))
            .collect();
        j["expected"]["domain_volume"]["epoch"] = Value::Array(epoch);
        std::fs::write(dir.join(INDEX), serde_json::to_string_pretty(&j).unwrap()).unwrap();
        dir
    }

    /// A bundle of two epochs is replayed over both, with the volume of
    /// the domain compared on both sides of each event; a run stops with
    /// MOV007 where it would leave the epoch it started in, since the
    /// hand-over of the solution is stage EN1.
    #[test]
    fn several_epochs_are_replayed_and_a_run_stops_at_the_event() {
        let dir = two_epochs("two-epochs");
        let rep = replayed(&dir, 15.0);
        passed(&rep, "two epochs");
        assert_eq!(rep.epochs.len(), 2);
        let e = check(&rep, "event_domain_volume");
        assert_eq!(e.count, 2, "one comparison per event");
        assert!(e.worst < 1e-12, "volume across the events {:e}", e.worst);
        // 295 degrees + 1.8 degrees per step: the third step ends behind
        // the event at 300 degrees
        let t = with_bundle(&dir).replace("start_angle = 180.0", "start_angle = 295.0");
        assert!(t.contains("start_angle = 295.0"));
        let (code, msg) = refused(&t, "two_epochs");
        assert_eq!(code, "MOV007", "{msg}");
        assert!(msg.contains("epoch 0"), "{msg}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A bundle file that is not the one the index names by its digest is
    /// refused with MOV006, in the replay and in a run.
    #[cfg(feature = "blake3")]
    #[test]
    fn a_changed_bundle_file_is_refused() {
        let src = root().join("examples/bundles/piston_box");
        let dir = scratch("digest");
        std::fs::copy(src.join("epoch_000.vtkhdf"), dir.join("epoch_000.vtkhdf")).unwrap();
        let mut j: Value =
            serde_json::from_str(&std::fs::read_to_string(src.join(INDEX)).unwrap()).unwrap();
        let old = j["files"][0]["blake3"].as_str().unwrap().to_string();
        let new: String = old
            .chars()
            .map(|c| if c == '0' { '1' } else { '0' })
            .collect();
        j["files"][0]["blake3"] = json!(new);
        std::fs::write(dir.join(INDEX), serde_json::to_string_pretty(&j).unwrap()).unwrap();
        let e = replay::run(
            &Options {
                bundle: dir.clone(),
                ..Options::default()
            },
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(diag::of_error(&e).code, "MOV006", "{e:#}");
        let (code, msg) = refused(&with_bundle(&dir), "digest");
        assert_eq!(code, "MOV006", "{msg}");
        assert!(msg.contains("epoch_000.vtkhdf"), "{msg}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The wall and its mesh are two things (maintainer 2026-12-04, step 32
    /// page, section 5). On the example bundle, over 36 degrees of crank
    /// angle: the side walls are walls at rest whose nodes slide in the
    /// wall; the piston has the velocity of its nodes; the head is at rest
    /// with its nodes.
    #[test]
    fn walls_keep_their_velocity_while_the_mesh_slides() {
        use foehncraft_flow::motion::{Deforming, bundle_start};
        let case = FlowCase::from_toml(&text("engine_piston_bundle.toml"), &cases()).unwrap();
        let start = bundle_start(&case, false).unwrap().unwrap();
        let mesh = start.mesh.mesh;
        let ni = mesh.n_interior_faces();
        let mut d = Deforming::new(&case, &mesh, 0.0).unwrap().unwrap();
        let before = d.mesh.points.clone();
        let dt = 5.0e-3;
        let mut g = d.advance(dt).unwrap();
        g.set_step([1.0, -1.0, 0.0], dt);
        let zero = vec![0.0; mesh.n_faces() - ni];
        let u = g.wall_velocities(ni, &[zero.clone(), zero.clone(), zero]);
        let after = &d.mesh.points;
        let node_velocity = |n: u32| -> [f64; 3] {
            let (a, b) = (before[n as usize], after[n as usize]);
            [(b[0] - a[0]) / dt, (b[1] - a[1]) / dt, (b[2] - a[2]) / dt]
        };
        let piston = mesh
            .boundaries
            .iter()
            .find(|p| p.name == "piston")
            .expect("the example has a piston");
        // the piston moves towards the head at x = 0
        let speed = -node_velocity(mesh.face(piston.range().start)[0])[0];
        assert!(speed > 0.5, "the piston moved at {speed} m/s");
        let tol = 1e-12 * speed;
        let (mut sliding_faces, mut slid, mut worst) = (0, 0, 0.0f64);
        for p in &mesh.boundaries {
            for f in p.range() {
                let w = [u[0][f - ni], u[1][f - ni], u[2][f - ni]];
                let nodes = mesh.face(f);
                match p.name.as_str() {
                    "piston" => {
                        for &n in nodes {
                            let v = node_velocity(n);
                            for k in 0..3 {
                                assert!(
                                    (w[k] - v[k]).abs() <= tol,
                                    "piston face {f}: wall {w:?}, node {v:?}"
                                );
                            }
                        }
                    }
                    "head" => {
                        assert_eq!(w, [0.0; 3], "head face {f}");
                        for &n in nodes {
                            assert_eq!(node_velocity(n), [0.0; 3], "head node {n}");
                        }
                    }
                    side => {
                        // a wall at rest for the flow ...
                        for k in 0..3 {
                            worst = worst.max(w[k].abs());
                            assert!(w[k].abs() <= tol, "{side} face {f}: wall velocity {w:?}");
                        }
                        // ... whose nodes slide in the wall, along x
                        sliding_faces += 1;
                        let mut moved = false;
                        for &n in nodes {
                            let v = node_velocity(n);
                            assert_eq!([v[1], v[2]], [0.0; 2], "{side} node {n} left the wall");
                            moved |= v[0].abs() > 0.05 * speed;
                        }
                        slid += usize::from(moved);
                    }
                }
            }
        }
        // 4 side walls of 12 × 10 faces; only the row at the head has nodes
        // that hardly move
        assert_eq!(sliding_faces, 480);
        assert!(slid >= 440, "{slid} of {sliding_faces} side faces slid");
        println!("piston {speed} m/s, largest side wall velocity {worst:e} m/s");
    }

    /// The run moved by the bundle is the run moved by the same motion
    /// written as an expression (stage MS0): a quarter revolution from the
    /// bottom dead centre, 50 steps. p₀, the volume and the mass agree to
    /// round-off; the gas is on the isentrope to the time error.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
    fn bundle_run_is_the_expression_run() {
        let quarter = |file: &str| {
            let t = text(file);
            assert!(t.contains("end_time = 0.05"), "{file}");
            t.replace("end_time = 0.05", "end_time = 0.0125")
        };
        let b = run_case(&quarter("engine_piston_bundle.toml"), "bundle");
        let x = run_case(&quarter("engine_piston_expression.toml"), "expression");
        let (sb, sx) = (&b.solves[0], &x.solves[0]);
        let motion = |s: &foehncraft_flow::case::Solve| {
            s.transient.as_ref().unwrap().mesh_motion.clone().unwrap()
        };
        let (mb, mx) = (motion(sb), motion(sx));
        let angle = mb.crank_angle.unwrap();
        assert!((angle - 270.0).abs() < 1e-9, "crank angle {angle}");
        assert_eq!(mb.device.as_deref(), Some("cpu"));
        assert_eq!(mx.crank_angle, None);
        let rel = |a: f64, b: f64| (a / b - 1.0).abs();
        assert!(
            rel(mb.volume, mx.volume) < 1e-12,
            "volumes {} and {}",
            mb.volume,
            mx.volume
        );
        assert!(mb.closure_max < 1e-13, "closure {:e}", mb.closure_max);
        assert!((mb.volume_ratio_max - 1.0).abs() < 1e-12);
        assert!(rel(mb.volume_ratio_min, mx.volume_ratio_min) < 1e-12);
        let (db, dx) = (sb.density.as_ref().unwrap(), sx.density.as_ref().unwrap());
        assert!(rel(db.p0, dx.p0) < 1e-10, "p₀ {} and {}", db.p0, dx.p0);
        assert!(rel(db.mass, dx.mass) < 1e-12);
        assert!(rel(db.mass, db.mass_start) < 1e-12, "the mass of the gas");
        // the isentrope p₀ V^γ = const at the volume of the moved mesh
        let gamma = CP / (CP - R_GAS);
        let exact = P_OP * (V0 / mb.volume).powf(gamma);
        assert!(
            rel(db.p0, exact) < 1e-3,
            "p₀ {} against the isentrope {exact}",
            db.p0
        );
        assert!(db.p0 > 1.9 * P_OP, "the gas was not compressed: {}", db.p0);
    }
}

/// ENG001 and MOV001: the engine table and the bundle belong together, the
/// speed is a positive number, and a bundle stands neither next to a
/// displacement nor next to a mesh of the case.
#[test]
fn engine_and_bundle_settings_are_checked() {
    let base = text("engine_piston_bundle.toml");
    let stopped = base.replace("speed = 1200.0", "speed = 0.0");
    assert_ne!(stopped, base);
    let (code, msg) = refused(&stopped, "speed");
    assert_eq!(code, "ENG001", "{msg}");
    // the bundle without the engine table
    let alone: String = base
        .lines()
        .filter(|l| {
            !(l.starts_with("[engine]")
                || l.starts_with("speed =")
                || l.starts_with("start_angle ="))
        })
        .map(|l| format!("{l}\n"))
        .collect();
    // (the comments of the case still speak of the table)
    assert!(!alone.lines().any(|l| l.starts_with("[engine]")));
    let (code, msg) = refused(&alone, "no_engine");
    assert_eq!(code, "ENG001", "{msg}");
    // the engine table without a bundle
    let other = format!(
        "{}\n[engine]\nspeed = 1200.0\n",
        text("engine_piston_expression.toml")
    );
    let (code, msg) = refused(&other, "no_bundle");
    assert_eq!(code, "ENG001", "{msg}");
    // two sources of the motion
    let old = "bundle = \"../../bundles/piston_box\"";
    let both = base.replace(old, &format!("{old}\ndisplacement = [0.0, 0.0, 0.0]"));
    assert_ne!(both, base);
    let (code, msg) = refused(&both, "two_sources");
    assert_eq!(code, "MOV001", "{msg}");
    // two meshes
    let meshes = format!(
        "{base}\n[mesh.generate]\ntype = \"hex\"\ndimension = 3\nupper = [0.1, 0.1, 0.1]\ncells = [2, 2, 2]\n"
    );
    let (code, msg) = refused(&meshes, "two_meshes");
    assert_eq!(code, "MOV001", "{msg}");
    // a bundle directory that is none
    let missing = with_bundle(&scratch("no-bundle-here"));
    let (code, msg) = refused(&missing, "missing");
    assert_eq!(code, "MOV005", "{msg}");
}
