//! The motion bundle of the mesher in the solver (engine stage EN0, L55,
//! D404, D405): the replay of a bundle without flow with its thirteen
//! checks (among them the device's geometry against the host's, bit for
//! bit) on every cell type; a run moved by the bundle against the same
//! run moved by an expression; and the refusals ENG001, MOV001, MOV006 and
//! MOV007.
//!
//! The hand-over between the epoch meshes of a bundle (engine stage EN1):
//! a uniform stream through layer events (check V1), the compression of a
//! closed gas volume by ten through layer events against the isentrope
//! and against the run on one epoch mesh (V3), a restart from a file
//! across an event, the run on two ranks, and the refusals MOV007 and
//! MOV009. The transfer itself (V2) is tested in
//! `foehncraft_flow::handover`.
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

/// A fresh folder of this test process: two test runs at the same time
/// (two check scripts on one checkout) must not open each other's HDF5
/// files, which libhdf5 refuses with "unable to lock file" (seen once on
/// macOS, errno 35).
fn scratch(tag: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("engine-bundle-{tag}-{}", std::process::id()));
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
    use foehncraft_flow::handover::EventRecord;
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
        assert_eq!(rep.checks.len(), 13, "{label}: the list of checks");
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
        assert_eq!(check(&rep, "transfer_closure").count, 0);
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
    /// the domain compared on both sides of each event. Its events name
    /// transfer files that are not there: the replay says so in a note,
    /// and a run stops with MOV009 at the event it cannot pass (engine
    /// stage EN1 hands the solution over with the transfer file).
    #[test]
    fn several_epochs_are_replayed_and_a_run_needs_the_transfer_file() {
        let dir = two_epochs("two-epochs");
        let rep = replayed(&dir, 15.0);
        passed(&rep, "two epochs");
        assert_eq!(rep.epochs.len(), 2);
        let e = check(&rep, "event_domain_volume");
        assert_eq!(e.count, 2, "one comparison per event");
        assert!(e.worst < 1e-12, "volume across the events {:e}", e.worst);
        assert_eq!(check(&rep, "transfer_closure").count, 0);
        assert!(
            rep.notes
                .iter()
                .any(|n| n.contains("transfer_000.h5") && n.contains("MOV009")),
            "{:?}",
            rep.notes
        );
        // 295 degrees + 1.8 degrees per step: the third step lands on the
        // event at 300 degrees
        let t = with_bundle(&dir).replace("start_angle = 180.0", "start_angle = 295.0");
        assert!(t.contains("start_angle = 295.0"));
        let (code, msg) = refused(&t, "two_epochs");
        assert_eq!(code, "MOV009", "{msg}");
        assert!(msg.contains("transfer_000.h5"), "{msg}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A bundle with layer events (engine stage EN1,
    /// [`foehncraft_flow::bundle_example`]): bands of 4, 7 and 12 cell
    /// layers along the axis, the two layers at the head kept by every
    /// epoch, one revolution per cycle. Five epochs and five events: 0 at
    /// 71.714, 1 at 111.961, 2 at 248.039 and 3 at 288.286 degrees with
    /// the piston on the crank, and 4 at 360 degrees between two equal
    /// meshes. `ramp`: the piston at constant speed between the dead
    /// centres.
    fn layered(tag: &str, ramp: bool) -> PathBuf {
        let dir = scratch(tag);
        let spec = ExampleSpec {
            cells: [12, 6, 6],
            layers: vec![4, 7, 12],
            keep: 2,
            period: 360.0,
            ramp,
            ..ExampleSpec::default()
        };
        write(&dir, &spec).unwrap();
        dir
    }

    /// Runs a case text; the report and its output directory.
    fn run_kept(text: &str, name: &str) -> (FlowReport, PathBuf) {
        let case = FlowCase::from_toml(text, &cases()).unwrap();
        let dir = scratch(&format!("run-{name}"));
        let rep = run(&case, name, &dir, |_| {}).unwrap();
        (rep, dir)
    }

    fn motion_of(rep: &FlowReport) -> foehncraft_flow::motion::MotionSummary {
        rep.solves[0]
            .transient
            .as_ref()
            .unwrap()
            .mesh_motion
            .clone()
            .unwrap()
    }

    fn rel(a: f64, b: f64) -> f64 {
        (a / b - 1.0).abs()
    }

    /// The kinetic energy that the books of a run let flow through the
    /// piston, as a fraction of the work of the pressure on it: zero when
    /// the piston is a wall in every step, also in the first one after an
    /// event or after a restart from a file.
    fn through_the_piston(rep: &FlowReport) -> f64 {
        let run = rep.solves[0]
            .balance
            .as_ref()
            .and_then(|b| b.run.as_ref())
            .expect("the books of the run");
        let piston = run
            .boundaries
            .iter()
            .find(|b| b.boundary == "piston")
            .expect("the piston in the books");
        assert!(piston.pressure_power != 0.0);
        (piston.convective_power / piston.pressure_power).abs()
    }

    /// What every hand-over keeps, whatever the flow: the transfer closes,
    /// both time levels go over, the mass and the momentum are those of
    /// before, and the repair leaves every cell the net outflow it had.
    fn kept_by(e: &EventRecord, label: &str) {
        assert!(
            e.closure.worst() < 1e-12,
            "{label}: closure {:?}",
            e.closure
        );
        assert_eq!(e.levels, 2, "{label}: time levels");
        assert!(
            rel(e.volume[1], e.volume[0]) < 1e-13,
            "{label}: volume {:?}",
            e.volume
        );
        assert!(
            rel(e.mass[1], e.mass[0]) < 1e-13,
            "{label}: mass {:?}",
            e.mass
        );
        let size = e.momentum[0]
            .iter()
            .fold(0.0_f64, |a, x| a.max(x.abs()))
            .max(f64::MIN_POSITIVE);
        for d in 0..3 {
            assert!(
                (e.momentum[1][d] - e.momentum[0][d]).abs() < 1e-12 * size,
                "{label}: momentum {:?}",
                e.momentum
            );
        }
        assert!(e.boundary_flow > 0.0, "{label}: no boundary flow");
        assert!(
            e.continuity[1] <= 1e-10 * e.boundary_flow,
            "{label}: continuity {:?} of {:e} kg/s",
            e.continuity,
            e.boundary_flow
        );
        assert!(e.faces_kept > 0 && e.faces_kept <= e.faces, "{label}");
    }

    /// The layer events of the example are replayed with their transfer
    /// files: each closes against its two meshes to round-off. A transfer
    /// file of another event is refused with MOV009.
    #[test]
    fn layer_events_are_replayed_with_their_transfer_files() {
        let dir = layered("layers-replay", false);
        let rep = replayed(&dir, 15.0);
        passed(&rep, "layers");
        assert_eq!(rep.epochs.len(), 5);
        assert_eq!(check(&rep, "event_domain_volume").count, 5);
        let t = check(&rep, "transfer_closure");
        assert_eq!(t.count, 5, "one transfer per event");
        assert!(t.worst < 1e-12, "closure {:e}", t.worst);
        // the events 0 and 1 with each other's files
        let index = dir.join(INDEX);
        let mut j: Value = serde_json::from_str(&std::fs::read_to_string(&index).unwrap()).unwrap();
        let (a, b) = (
            j["events"][0]["transfer"].clone(),
            j["events"][1]["transfer"].clone(),
        );
        assert_ne!(a, b);
        j["events"][0]["transfer"] = b;
        j["events"][1]["transfer"] = a;
        std::fs::write(&index, serde_json::to_string_pretty(&j).unwrap()).unwrap();
        let e = replay::run(
            &Options {
                bundle: dir.clone(),
                ..Options::default()
            },
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(diag::of_error(&e).code, "MOV009", "{e:#}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The case of check V1: a fluid of constant density that the piston
    /// pushes out through the head at constant speed, between slip walls,
    /// started as the uniform stream it stays (3.44 m/s: 86 mm stroke in
    /// half a revolution at 1200 rev/min).
    fn plug_flow(dir: &Path) -> String {
        let mut t = format!(
            "case_format = \"0.6\"\n\n[mesh_motion]\nbundle = '{}'\n\n[engine]\nspeed = \
             1200.0\nstart_angle = 180.0\n\n[fluid]\ndensity = 1.2\nviscosity = \
             1.8e-5\n\n[initial]\nvelocity = [-3.44, 0.0, 0.0]\n\n[boundary.head]\ntype = \
             \"static-pressure-outlet\"\npressure = 0.0\n[boundary.piston]\ntype = \"wall\"\n",
            dir.display()
        );
        for side in ["ymin", "ymax", "zmin", "zmax"] {
            t.push_str(&format!("[boundary.{side}]\ntype = \"symmetry\"\n"));
        }
        t.push_str(
            "\n[time]\nscheme = \"bdf2\"\ntime_step = 2.5e-4\nend_time = \
             0.0225\n\n[solver]\nouter_iterations = 30\nouter_tolerance = \
             1e-10\n\n[verification]\nrequire_convergence = false\n\n[output]\nwall_csv = \
             false\n",
        );
        t
    }

    /// The largest deviation of the cell velocities of a restart file
    /// from the stream of [`plug_flow`] (m/s), and the largest pressure
    /// (Pa).
    fn off_the_stream(restart: &Path) -> (f64, f64) {
        let r = foehncraft_flow::restart::read(restart).unwrap();
        let u = &r.state.u;
        let mut worst = 0.0_f64;
        for c in 0..u.x.len() {
            worst = worst
                .max((u.x[c] + 3.44).abs())
                .max(u.y[c].abs())
                .max(u.z[c].abs());
        }
        let p = r.state.p.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
        (worst, p)
    }

    /// Check V1 of stage EN1: a uniform stream stays uniform through layer
    /// events. The piston moves at constant speed and pushes a fluid of
    /// constant density out through the head; 162 degrees of crank angle
    /// with two events, each to a mesh with fewer layers. At the end
    /// every cell has the velocity of the piston to round-off and no
    /// pressure, and the rows of the events are zero: the kinetic energy
    /// is unchanged and the fluxes of the new faces are continuous before
    /// the repair touches them.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
    fn a_uniform_stream_passes_layer_events_unchanged() {
        let dir = layered("plug", true);
        let (rep, out) = run_kept(&plug_flow(&dir), "plug");
        let m = motion_of(&rep);
        assert!((m.crank_angle.unwrap() - 342.0).abs() < 1e-9);
        assert_eq!(m.epoch, Some(4));
        assert_eq!(m.events.iter().map(|e| e.event).collect::<Vec<_>>(), [2, 3]);
        for e in &m.events {
            let label = format!("event {}", e.event);
            kept_by(e, &label);
            assert!(e.rows > 0 && e.cells_to < e.cells_from, "{label}");
            assert!(
                rel(e.kinetic_energy[1], e.kinetic_energy[0]) < 1e-12,
                "{label}: kinetic energy {:?}",
                e.kinetic_energy
            );
            // the interpolated uniform velocity is continuous as it is
            assert!(
                e.continuity[0] <= 1e-10 * e.boundary_flow,
                "{label}: continuity before the repair {:e} of {:e} kg/s",
                e.continuity[0],
                e.boundary_flow
            );
            assert!(
                e.kept_flux_change <= 1e-10 * e.boundary_flow,
                "{label}: a kept flux changed by {:e} kg/s",
                e.kept_flux_change
            );
            assert_eq!(e.limited_velocity, 0, "{label}");
            println!(
                "{label}: kinetic energy {:+.1e}, continuity {:.1e} -> {:.1e} of {:.1e} kg/s",
                e.kinetic_energy[1] / e.kinetic_energy[0] - 1.0,
                e.continuity[0],
                e.continuity[1],
                e.boundary_flow
            );
        }
        let (du, p) = off_the_stream(&out.join("restart.h5"));
        println!("largest deviation from the stream {du:.1e} m/s, largest pressure {p:.1e} Pa");
        assert!(du < 1e-10, "the stream is off by {du:e} m/s");
        assert!(p < 1e-8, "a pressure of {p:e} Pa");
        // events.csv: a row per event after the two comment lines and the
        // header
        let csv = std::fs::read_to_string(out.join("events.csv")).unwrap();
        let rows: Vec<&str> = csv.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(rows.len(), 3, "{csv}");
        assert!(rows[0].starts_with("event,step,time,crank_angle"), "{csv}");
        assert!(rows[1].starts_with("2,"), "{csv}");
        let _ = std::fs::remove_dir_all(&out);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The same run on two ranks (every rank maps the state at an event
    /// and the mesh of the next epoch is partitioned afresh) ends with
    /// the fields of the run on one rank.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
    fn layer_events_on_two_ranks_are_those_of_one_rank() {
        use foehncraft_flow::engine::{self, RunOptions};
        let dir = layered("plug-ranks", true);
        let text = plug_flow(&dir);
        let on = |ranks: usize| -> (PathBuf, Vec<EventRecord>) {
            let mut case = FlowCase::from_toml(&text, &cases()).unwrap();
            case.run.rank_count = ranks;
            case.run.threads = Some(ranks);
            let out = scratch(&format!("run-plug-ranks-{ranks}"));
            engine::run(&case, "plug", &out, &RunOptions::default(), |_| {}).unwrap();
            let j: Value =
                serde_json::from_str(&std::fs::read_to_string(out.join("result.json")).unwrap())
                    .unwrap();
            let events = serde_json::from_value(
                j["solves"][0]["transient"]["mesh_motion"]["events"].clone(),
            )
            .unwrap();
            (out, events)
        };
        let (one, e1) = on(1);
        let (two, e2) = on(2);
        assert_eq!(e1.len(), 2);
        assert_eq!(e2.len(), 2);
        for (a, b) in e1.iter().zip(&e2) {
            let label = format!("event {} on two ranks", b.event);
            kept_by(b, &label);
            assert_eq!(
                (a.event, a.step, a.rows, a.pairs, a.faces_kept, a.faces),
                (b.event, b.step, b.rows, b.pairs, b.faces_kept, b.faces),
                "{label}"
            );
            assert!(
                rel(b.kinetic_energy[1], a.kinetic_energy[1]) < 1e-12,
                "{label}"
            );
        }
        let (du, p) = off_the_stream(&two.join("restart.h5"));
        println!("two ranks: deviation from the stream {du:.1e} m/s, pressure {p:.1e} Pa");
        assert!(du < 1e-10, "the stream is off by {du:e} m/s on two ranks");
        assert!(p < 1e-8, "a pressure of {p:e} Pa on two ranks");
        let (a, b) = (
            foehncraft_flow::restart::read(&one.join("restart.h5")).unwrap(),
            foehncraft_flow::restart::read(&two.join("restart.h5")).unwrap(),
        );
        assert_eq!(a.cell_id, b.cell_id, "the order of the whole mesh");
        let worst = a
            .state
            .u
            .x
            .iter()
            .zip(&b.state.u.x)
            .fold(0.0_f64, |w, (x, y)| w.max((x - y).abs()));
        assert!(worst < 1e-11, "one rank against two: {worst:e} m/s");
        for d in [&one, &two, &dir] {
            let _ = std::fs::remove_dir_all(d);
        }
    }

    /// Check V3 of stage EN1: the adiabatic compression of a closed gas
    /// volume by ten and its expansion, one revolution through five layer
    /// events (two to coarser meshes, the event between two equal meshes
    /// at the top dead centre, two to finer meshes), against the same run
    /// on one epoch mesh. Every event keeps the mass and p₀ to round-off;
    /// the event between equal meshes changes nothing at all; at the top
    /// dead centre the gas is on the isentrope to the time error, and
    /// after the revolution it is back at its start pressure (no entropy
    /// from the events).
    #[test]
    #[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
    fn closed_compression_passes_layer_events() {
        let dir = layered("layers-gas", false);
        let single = scratch("layers-gas-one-epoch");
        write(
            &single,
            &ExampleSpec {
                cells: [12, 6, 6],
                period: 360.0,
                ..ExampleSpec::default()
            },
        )
        .unwrap();
        let rep = run_case(&with_bundle(&dir), "layers");
        let one = run_case(&with_bundle(&single), "one-epoch");
        let m = motion_of(&rep);
        assert!((m.crank_angle.unwrap() - 540.0).abs() < 1e-9);
        assert_eq!(m.epoch, Some(2), "back in the epoch of the start");
        assert_eq!(
            m.events.iter().map(|e| e.event).collect::<Vec<_>>(),
            [2, 3, 4, 0, 1]
        );
        assert!(motion_of(&one).events.is_empty());
        let gamma = CP / (CP - R_GAS);
        for e in &m.events {
            let label = format!("event {}", e.event);
            kept_by(e, &label);
            let p0 = e.p0.expect("the pressure of the closed volume");
            assert!(rel(p0[1], p0[0]) < 1e-12, "{label}: p₀ {p0:?}");
            let temperature = e
                .scalars
                .iter()
                .find(|(n, _)| n == "temperature")
                .expect("the temperature of the gas");
            // (Σ ρ T V = p₀ V M / R of an ideal gas)
            assert!(
                rel(temperature.1[1], temperature.1[0]) < 1e-12,
                "{label}: {temperature:?}"
            );
            let ke = e.kinetic_energy[1] / e.kinetic_energy[0] - 1.0;
            println!(
                "{label} at {:.3} degrees: {} -> {} cells, kinetic energy {ke:+.2e}, p0 {:.6e} Pa",
                e.crank_angle, e.cells_from, e.cells_to, p0[1]
            );
            if e.rows == 0 {
                // between two equal meshes: nothing changes
                assert_eq!(e.faces_kept, e.faces, "{label}");
                assert!(ke.abs() < 1e-12, "{label}: kinetic energy {ke:e}");
                assert!(
                    e.kept_flux_change <= 1e-10 * e.boundary_flow,
                    "{label}: a flux changed by {:e} of {:e} kg/s",
                    e.kept_flux_change,
                    e.boundary_flow
                );
                // the top dead centre: the isentrope p₀ V^γ = const
                let exact = P_OP * 10.0_f64.powf(gamma);
                assert!(
                    rel(p0[0], exact) < 3e-3,
                    "p₀ {} at the top dead centre against {exact}",
                    p0[0]
                );
            } else {
                // the average over a coarser cell takes kinetic energy,
                // the linear profile in a finer one gives it back: a per
                // cent of a small number (the gas moves at Mach 0.02)
                assert!(ke.abs() < 2e-2, "{label}: kinetic energy {ke:e}");
                assert_eq!(ke < 0.0, e.cells_to < e.cells_from, "{label}: {ke:e}");
            }
        }
        let (d, d1) = (
            rep.solves[0].density.as_ref().unwrap(),
            one.solves[0].density.as_ref().unwrap(),
        );
        assert!(rel(d.mass, d.mass_start) < 1e-12, "the mass of the gas");
        assert!(rel(d.mass, d1.mass) < 1e-12, "the mass of both runs");
        println!(
            "p0 after the revolution: {:.4} Pa through 5 events, {:.4} Pa on one epoch mesh",
            d.p0, d1.p0
        );
        // back at the start pressure to the time error of the run, with
        // and without events
        assert!(rel(d.p0, P_OP) < 2e-4, "p₀ {} after the revolution", d.p0);
        assert!(rel(d.p0, d1.p0) < 5e-5, "p₀ {} against {}", d.p0, d1.p0);
        // the books: the piston stays a wall in the first step after an
        // event (the state on the new mesh has the flux of its walls)
        let through = through_the_piston(&rep);
        println!("kinetic energy through the piston in the books: {through:.1e} of its work");
        assert!(
            through < 1e-9,
            "the books let {through:e} through the piston"
        );
        for d in [&dir, &single] {
            let _ = std::fs::remove_dir_all(d);
        }
    }

    /// A restart from a file across an event: the run is stopped in the
    /// second epoch it passes (ten steps after the event at 248.039
    /// degrees, so that the steps of both runs are the same), continued
    /// from the file through the next event, and ends as the run without
    /// a stop. The file names its epoch and holds the state of the
    /// variable density.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
    fn a_restart_from_a_file_passes_the_next_event() {
        let dir = layered("layers-restart", false);
        let base = with_bundle(&dir);
        assert!(base.contains("end_time = 0.05"));
        let until = |end: &str| base.replace("end_time = 0.05", &format!("end_time = {end}"));
        // the event is at t = (248.039 − 180)/7200 s; ten steps of 0.25 ms
        // later
        let stop = (248.039 - 180.0) / 7200.0 + 10.0 * 2.5e-4;
        let (first, a) = run_kept(&until(&format!("{stop:e}")), "restart-first");
        assert_eq!(motion_of(&first).epoch, Some(3));
        let file = a.join("restart.h5");
        assert_eq!(foehncraft_flow::restart::epoch(&file).unwrap(), Some(3));
        let r = foehncraft_flow::restart::read(&file).unwrap();
        let density = r.density.expect("the state of the variable density");
        assert!(rel(density.p0, first.solves[0].density.as_ref().unwrap().p0) < 1e-15);
        let second = format!(
            "{}\n[run]\nrestart = '{}'\n",
            until("0.016"),
            file.display()
        );
        let b = run_case(&second, "restart-second");
        let c = run_case(&until("0.016"), "restart-none");
        let (mb, mc) = (motion_of(&b), motion_of(&c));
        assert_eq!(mb.epoch, Some(4));
        assert_eq!(mb.events.iter().map(|e| e.event).collect::<Vec<_>>(), [3]);
        assert_eq!(
            mc.events.iter().map(|e| e.event).collect::<Vec<_>>(),
            [2, 3]
        );
        kept_by(&mb.events[0], "event 3 after the restart");
        let (db, dc) = (
            b.solves[0].density.as_ref().unwrap(),
            c.solves[0].density.as_ref().unwrap(),
        );
        println!(
            "p0 {:.9e} Pa after the restart, {:.9e} Pa without",
            db.p0, dc.p0
        );
        assert!(rel(db.p0, dc.p0) < 1e-10, "p₀ {} against {}", db.p0, dc.p0);
        assert!(rel(db.mass, dc.mass) < 1e-13);
        assert!(rel(db.mass, db.mass_start) < 1e-13, "the mass of the gas");
        assert!(rel(mb.volume, mc.volume) < 1e-13);
        // the books of the restarted run start from a piston that is a
        // wall
        let through = through_the_piston(&b);
        assert!(
            through < 1e-9,
            "the books let {through:e} through the piston"
        );
        for d in [&a, &dir] {
            let _ = std::fs::remove_dir_all(d);
        }
    }

    /// What the hand-over does not carry is refused before the run when
    /// its end lies behind the event (MOV007): statistics of the run
    /// belong to one mesh. A run that ends at the event is accepted.
    #[test]
    fn what_the_hand_over_does_not_carry_is_refused_before_the_run() {
        let dir = layered("layers-refused", true);
        let stats = format!(
            "{}\n[output.statistics]\nstart = 0.0\nbatches = 2\n",
            plug_flow(&dir)
        );
        let (code, msg) = refused(&stats, "statistics");
        assert_eq!(code, "MOV007", "{msg}");
        assert!(msg.contains("statistics"), "{msg}");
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
