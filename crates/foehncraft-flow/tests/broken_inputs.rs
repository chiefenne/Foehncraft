//! Broken-input corpus of the case readers (D202): the flow, mesh, scalar,
//! Poisson, benchmark and reactor case files of `examples/cases` and the
//! YAML reaction mechanisms, damaged in many ways, must end in an error
//! with a diagnostic code other than `GEN001` (the code of "no more
//! specific code"), never in a panic or a hang. A
//! broken mesh file named by a flow case ends in `MESH003`, and the damaged
//! index of a motion bundle of the mesher (engine stage EN0) in `MOV005`,
//! `MOV006` or `MOV008`.
//!
//! The mesh readers have their own corpus (foehncraft-mesh,
//! `tests/broken_inputs.rs`); here the case layer is checked to give their
//! errors a code.

use foehncraft_flow::case::{FlowCase, check_case};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Duration;

const LIMIT: Duration = Duration::from_secs(30);

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Runs `f` on its own thread; a panic or a run past [`LIMIT`] fails, an
/// error must carry a specific code. Returns the code (`None`: no error).
fn guarded(label: &str, f: impl FnOnce() -> anyhow::Result<()> + Send + 'static) -> Option<String> {
    let (tx, rx) = mpsc::channel();
    std::thread::Builder::new()
        .stack_size(64 << 20)
        .spawn(move || {
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                f().map_err(|e| Box::new(diag::of_error(&e)))
            }));
            let _ = tx.send(r);
        })
        .expect("thread");
    match rx.recv_timeout(LIMIT) {
        Ok(Ok(Ok(()))) => None,
        Ok(Ok(Err(d))) => {
            assert_ne!(
                d.code,
                diag::GENERAL,
                "{label}: an error without a specific diagnostic code: {}",
                d.message
            );
            assert!(!d.message.trim().is_empty(), "{label}: an empty message");
            Some(d.code.to_string())
        }
        Ok(Err(p)) => {
            let m = p
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string()))
                .unwrap_or_default();
            panic!("{label}: the reader panicked: {m}")
        }
        Err(_) => panic!("{label}: the reader did not finish within {LIMIT:?}"),
    }
}

fn spread(n: usize, k: usize) -> Vec<usize> {
    if n <= k {
        return (0..n).collect();
    }
    (0..k).map(|i| i * n / k).collect()
}

/// The damaged versions of a case file.
fn mutations(text: &str) -> Vec<(String, Vec<u8>)> {
    let lines: Vec<&str> = text.lines().collect();
    let join = |v: &[&str]| v.join("\n").into_bytes();
    let mut out: Vec<(String, Vec<u8>)> = vec![
        ("empty".into(), Vec::new()),
        ("not TOML".into(), b"this is not a case file\n".to_vec()),
        ("invalid UTF-8".into(), {
            let mut v = text.as_bytes().to_vec();
            v.splice(0..0, [0xff, 0xfe, 0x00, 0x80]);
            v
        }),
        ("an unclosed table".into(), {
            let mut v = text.as_bytes().to_vec();
            v.extend_from_slice(b"\n[mesh\n");
            v
        }),
        ("a key twice".into(), {
            let mut v = text.as_bytes().to_vec();
            v.extend_from_slice(b"\ncase_format = \"0.6\"\ncase_format = \"0.6\"\n");
            v
        }),
        ("an unknown table".into(), {
            let mut v = text.as_bytes().to_vec();
            v.extend_from_slice(b"\n[no_such_table]\nx = 1\n");
            v
        }),
        ("deep nesting".into(), {
            let mut v = b"x = ".to_vec();
            v.extend(std::iter::repeat_n(b'[', 20_000));
            v
        }),
    ];
    for k in spread(lines.len(), 8) {
        out.push((format!("truncated after line {k}"), join(&lines[..k])));
    }
    // the key lines: values replaced, lines dropped and repeated
    let keyed: Vec<usize> = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| {
            let t = l.trim_start();
            !t.starts_with('#') && t.contains('=') && !t.starts_with('[')
        })
        .map(|(i, _)| i)
        .collect();
    const BAD: [&str; 12] = [
        "-1",
        "0",
        "1e999",
        "-1e308",
        "nan",
        "inf",
        "\"x\"",
        "[]",
        "[1, \"a\"]",
        "{}",
        "true",
        "18446744073709551616",
    ];
    for &i in &spread(keyed.len(), 16)
        .iter()
        .map(|&k| keyed[k])
        .collect::<Vec<_>>()
    {
        let (key, _) = lines[i].split_once('=').unwrap();
        for bad in BAD {
            let mut v = lines.clone();
            let line = format!("{key}= {bad}");
            v[i] = &line;
            out.push((format!("line {i}: {} = {bad}", key.trim()), join(&v)));
        }
        let mut v = lines.clone();
        v.remove(i);
        out.push((format!("line {i} dropped"), join(&v)));
        let mut v = lines.clone();
        v.insert(i, lines[i]);
        out.push((format!("line {i} twice"), join(&v)));
    }
    // the table headers dropped (keys land in the table above)
    for (i, l) in lines.iter().enumerate() {
        if l.trim_start().starts_with('[') {
            let mut v = lines.clone();
            v.remove(i);
            out.push((format!("header {} dropped", l.trim()), join(&v)));
        }
    }
    out
}

fn cases(dir: &str) -> Vec<PathBuf> {
    fn walk(d: &Path, out: &mut Vec<PathBuf>) {
        for e in std::fs::read_dir(d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().is_some_and(|x| x == "toml") {
                out.push(p);
            }
        }
    }
    let mut v = Vec::new();
    walk(&root().join("examples/cases").join(dir), &mut v);
    v.sort();
    assert!(!v.is_empty(), "no cases in {dir}");
    v
}

fn scratch(tag: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("broken-case-{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Every damaged version of every case of `dir` through `read`; the
/// damaged file is written next to the original's name in a scratch
/// directory (so relative paths of the original no longer resolve, which
/// must also end in a code).
fn corpus(dir: &str, sample: usize, read: fn(&Path) -> anyhow::Result<()>) {
    let all = cases(dir);
    let picks: Vec<PathBuf> = spread(all.len(), sample)
        .into_iter()
        .map(|i| all[i].clone())
        .collect();
    let tmp = scratch(dir);
    for case in picks {
        let text = std::fs::read_to_string(&case).unwrap();
        let name = case.file_name().unwrap().to_owned();
        for (what, m) in mutations(&text) {
            let p = tmp.join(&name);
            std::fs::write(&p, &m).unwrap();
            let label = format!("{dir} case {}, {what}", case.display());
            guarded(&label, move || read(&p));
        }
    }
}

/// The flow cases are damaged in memory and read against their own
/// directory, so that the mesh and table paths resolve and the validation
/// is reached; the invalid UTF-8 goes through a file.
#[test]
fn flow_case_reader_survives_the_corpus() {
    let all = cases("flow");
    let tmp = scratch("flow-utf8");
    let mut errors = 0;
    for case in &all {
        let text = std::fs::read_to_string(case).unwrap();
        let dir = case.parent().unwrap().to_path_buf();
        for (what, m) in mutations(&text) {
            let label = format!("flow case {}, {what}", case.display());
            let got = match String::from_utf8(m) {
                Ok(t) => {
                    let d = dir.clone();
                    guarded(&label, move || FlowCase::from_toml(&t, &d).map(|_| ()))
                }
                Err(e) => {
                    let p = tmp.join(case.file_name().unwrap());
                    std::fs::write(&p, e.as_bytes()).unwrap();
                    guarded(&label, move || FlowCase::from_file(&p).map(|_| ()))
                }
            };
            errors += got.is_some() as usize;
        }
    }
    assert!(errors > 1000, "only {errors} errors: is the damage seen?");
}

#[test]
fn mesh_case_reader_survives_the_corpus() {
    corpus("mesh", 12, |p| {
        foehncraft_mesh::case::MeshCase::from_file(p)
            .map(|_| ())
            .map_err(diag::case_error)
    });
}

#[test]
fn scalar_case_reader_survives_the_corpus() {
    corpus("scalar", 8, |p| {
        foehncraft_fv::case::ScalarCase::from_file(p)
            .map(|_| ())
            .map_err(diag::case_error)
    });
}

#[test]
fn poisson_case_reader_survives_the_corpus() {
    corpus("poisson", 5, |p| {
        foehncraft_fv::poisson::PoissonCase::from_file(p)
            .map(|_| ())
            .map_err(diag::case_error)
    });
}

#[test]
fn bench_case_reader_survives_the_corpus() {
    corpus("bench", 10, |p| {
        foehncraft_bench::case::G1Case::from_file(p)
            .map(|_| ())
            .map_err(diag::case_error)
    });
}

/// The reactor cases of the chemistry (SF2): read and checked up to the
/// start of the integration (mechanism and start mixture).
#[test]
fn reactor_case_reader_survives_the_corpus() {
    corpus("chemistry", 3, |p| {
        let (c, base) = foehncraft_flow::chemistry::reactor::read(p)?;
        foehncraft_flow::chemistry::reactor::prepare(&c, base.as_deref()).map(|_| ())
    });
}

/// The YAML mechanism reader (D103, SF2): the built-in global mechanisms
/// and the head of GRI-Mech 3.0 (its units, phase, first species and, cut
/// at a reaction, the first reactions), damaged as the case files and with
/// the YAML values replaced.
/// The FSCK and SLW look-up tables of `[radiation.gas]` (RA4): damaged
/// copies of a small valid table end in an error with a code, never in a
/// panic.
#[test]
fn radiation_table_reader_survives_the_corpus() {
    use foehncraft_flow::radiation::{GasModel, GasSection, check_gas_table};
    use foehncraft_radiation::kdist_table::{FORMAT, KdistTable};
    let t = KdistTable {
        format: FORMAT.into(),
        model: "fsck".into(),
        provenance: "corpus".into(),
        pressure: 101_325.0,
        t0: 1000.0,
        reference_temperature: 1000.0,
        reference_fractions: vec![0.1],
        g: vec![0.25, 0.75],
        w: vec![0.5, 0.5],
        cross_sections: Vec::new(),
        temperatures: vec![300.0, 1000.0, 2000.0],
        species: vec!["H2O".into()],
        fractions: vec![vec![0.05, 0.2]],
        k: (0..12).map(|i| 0.1 * (i + 1) as f64).collect(),
        a: vec![1.0; 6],
        band_fraction: vec![0.9, 0.95, 0.99],
    };
    let text = t.to_json().unwrap();
    let tmp = scratch("radiation-table");
    let section = |p: &Path| GasSection {
        model: GasModel::Fsck,
        x_h2o: 0.1,
        table: p.to_string_lossy().into_owned(),
        ..GasSection::default()
    };
    // the valid table is read
    let ok = tmp.join("ok.json");
    std::fs::write(&ok, &text).unwrap();
    check_gas_table(&section(&ok)).unwrap();
    let mut damaged = mutations(&text);
    for (key, bad) in [
        ("\"pressure\":101325.0", "\"pressure\":-1"),
        ("\"g\":[", "\"g\":[2.0, "),
        ("\"w\":[", "\"w\":[1e999, "),
        ("\"temperatures\":[", "\"temperatures\":[5000.0, "),
        ("\"k\":[", "\"k\":[-1.0, "),
        ("\"format\":\"", "\"format\":\"x"),
        ("\"species\":[", "\"species\":[\"N2\", "),
        ("\"band_fraction\":[", "\"band_fraction\":[7.0, "),
    ] {
        let compact: String = text.split_whitespace().collect::<Vec<_>>().join(" ");
        if compact.contains(key) {
            damaged.push((
                format!("{key} → {bad}"),
                compact.replace(key, bad).into_bytes(),
            ));
        }
    }
    damaged.push(("deep JSON nesting".into(), "[".repeat(20_000).into_bytes()));
    let mut errors = 0;
    for (what, m) in damaged {
        let p = tmp.join("t.json");
        std::fs::write(&p, &m).unwrap();
        let g = section(&p);
        errors += guarded(&format!("radiation table, {what}"), move || {
            check_gas_table(&g)
        })
        .is_some() as usize;
    }
    // a missing file
    let g = section(&tmp.join("missing.json"));
    assert!(guarded("radiation table, missing", move || check_gas_table(&g)).is_some());
    assert!(errors > 10, "only {errors} errors: is the damage seen?");
}

#[test]
fn mechanism_reader_survives_the_corpus() {
    use foehncraft_flow::chemistry::Mechanism;
    let dir = root().join("crates/foehncraft-flow/data/mechanisms");
    let gri = std::fs::read_to_string(dir.join("gri30.yaml")).unwrap();
    let head: Vec<&str> = gri.lines().collect();
    let cut = head
        .iter()
        .position(|l| l.starts_with("reactions:"))
        .unwrap()
        + 60;
    let texts = [
        (
            "westbrook-dryer-2",
            std::fs::read_to_string(dir.join("westbrook-dryer-2.yaml")).unwrap(),
        ),
        (
            "jones-lindstedt-4",
            std::fs::read_to_string(dir.join("jones-lindstedt-4.yaml")).unwrap(),
        ),
        ("gri30 head", head[..cut].join("\n")),
    ];
    let tmp = scratch("mechanism");
    let mut errors = 0;
    for (name, text) in &texts {
        let lines: Vec<&str> = text.lines().collect();
        let mut damaged = mutations(text);
        damaged.push(("anchors".into(), b"a: &x [*x, *x]\nb: *y\n".to_vec()));
        damaged.push(("deep YAML nesting".into(), "[".repeat(20_000).into_bytes()));
        let valued: Vec<usize> = lines
            .iter()
            .enumerate()
            .filter(|(_, l)| l.contains(": ") && !l.trim_start().starts_with('#'))
            .map(|(i, _)| i)
            .collect();
        for &i in &spread(valued.len(), 24)
            .iter()
            .map(|&k| valued[k])
            .collect::<Vec<_>>()
        {
            let (key, _) = lines[i].split_once(": ").unwrap();
            for bad in [
                "-1",
                "0",
                "1e999",
                ".nan",
                "x",
                "[]",
                "{}",
                "[1, a]",
                "{A: x}",
                "~",
                "\"unclosed",
            ] {
                let mut v = lines.clone();
                let line = format!("{key}: {bad}");
                v[i] = &line;
                damaged.push((
                    format!("line {i}: {} = {bad}", key.trim()),
                    v.join("\n").into_bytes(),
                ));
            }
        }
        for (what, m) in damaged {
            let label = format!("mechanism {name}, {what}");
            let p = tmp.join("m.yaml");
            std::fs::write(&p, &m).unwrap();
            let spec = p.to_string_lossy().into_owned();
            errors += guarded(&label, move || Mechanism::load(&spec, None).map(|_| ())).is_some()
                as usize;
        }
    }
    assert!(errors > 300, "only {errors} errors: is the damage seen?");
}

/// A flow case whose mesh file is broken (the hand-written inputs of the
/// mesh corpus, damaged copies of a valid mesh, a missing file) stops with
/// `MESH003`.
#[test]
fn broken_mesh_files_end_in_mesh003() {
    let meshes = root().join("crates/foehncraft-mesh/tests/data");
    let tmp = scratch("mesh003");
    let mut files: Vec<PathBuf> = std::fs::read_dir(meshes.join("broken"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x != "md"))
        .collect();
    files.sort();
    // damaged copies of valid meshes, written with their extension
    for (src, cut) in [
        ("box_tet_ascii.msh", 3),
        ("box_tet_binary.msh", 2),
        ("channel_2d.su2", 2),
        ("vtk/channel_mixed_zlib.vtu", 2),
        ("fluent_msh/channel_hex.msh", 2),
    ] {
        let b = std::fs::read(meshes.join(src)).unwrap();
        let name = Path::new(src)
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        let p = tmp.join(format!("half_{name}"));
        std::fs::write(&p, &b[..b.len() / cut]).unwrap();
        files.push(p);
    }
    files.push(tmp.join("missing.msh"));
    files.push(tmp.join("no_extension"));
    assert!(files.len() >= 12);
    for f in files {
        // a literal TOML string: no escapes in Windows paths
        let text = format!(
            "case_format = \"0.6\"\n[mesh]\nfile = '{}'\n[fluid]\ndensity = 1.0\n\
             viscosity = 1e-3\n[boundary.wall]\ntype = \"wall\"\n",
            f.display()
        );
        let label = format!("flow case with the mesh {}", f.display());
        let path = tmp.join("case.toml");
        let dir = tmp.clone();
        let code = guarded(&label, move || {
            let case = FlowCase::from_toml(&text, &dir)?;
            check_case(&case, &path, |_| {})
        });
        assert_eq!(code.as_deref(), Some("MESH003"), "{label}");
    }
}

/// The damaged versions of a JSON document: the text damaged, and every
/// node of the tree (of a list the first, the middle and the last entry)
/// replaced by values of the wrong kind or size and dropped, and every
/// list made one entry longer.
#[cfg(feature = "hdf5")]
fn json_mutations(text: &str) -> Vec<(String, Vec<u8>)> {
    use serde_json::Value;
    const SENTINEL: &str = "@@damaged@@";
    const BAD: [&str; 17] = [
        "null",
        "-1",
        "0",
        "1e308",
        "-1e308",
        "1e999",
        "nan",
        "\"x\"",
        "\"\"",
        "[]",
        "{}",
        "true",
        "1.5",
        "[1, \"a\"]",
        "18446744073709551616",
        "\"../x\"",
        "1e-300",
    ];
    // the nodes as JSON pointers
    fn walk(v: &Value, at: &str, out: &mut Vec<String>) {
        if !at.is_empty() {
            out.push(at.to_string());
        }
        match v {
            Value::Object(m) => {
                for (k, x) in m {
                    let k = k.replace('~', "~0").replace('/', "~1");
                    walk(x, &format!("{at}/{k}"), out);
                }
            }
            Value::Array(a) if !a.is_empty() => {
                let mut picks = vec![0, a.len() / 2, a.len() - 1];
                picks.dedup();
                for i in picks {
                    walk(&a[i], &format!("{at}/{i}"), out);
                }
            }
            _ => {}
        }
    }
    let doc: Value = serde_json::from_str(text).unwrap();
    let raw = text.as_bytes();
    let mut out: Vec<(String, Vec<u8>)> = vec![
        ("empty".into(), Vec::new()),
        ("not JSON".into(), b"this is not a bundle\n".to_vec()),
        (
            "invalid UTF-8".into(),
            [&[0xff, 0xfe, 0x00, 0x80][..], raw].concat(),
        ),
        ("deep nesting".into(), vec![b'['; 20_000]),
    ];
    for k in 0..8 {
        let cut = (k * raw.len() / 8 + 1).min(raw.len());
        out.push((format!("truncated after byte {cut}"), raw[..cut].to_vec()));
    }
    let mut nodes = Vec::new();
    walk(&doc, "", &mut nodes);
    let quoted = format!("\"{SENTINEL}\"");
    for at in &nodes {
        let mut d = doc.clone();
        *d.pointer_mut(at).unwrap() = Value::String(SENTINEL.into());
        let s = serde_json::to_string_pretty(&d).unwrap();
        for bad in BAD {
            out.push((
                format!("{at} = {bad}"),
                s.replace(&quoted, bad).into_bytes(),
            ));
        }
        let (parent, last) = at.rsplit_once('/').unwrap();
        let mut d = doc.clone();
        match d.pointer_mut(parent).unwrap() {
            Value::Object(m) => {
                m.remove(&last.replace("~1", "/").replace("~0", "~"));
            }
            Value::Array(a) => {
                a.remove(last.parse().unwrap());
            }
            _ => panic!("{at}: no parent"),
        }
        out.push((format!("{at} dropped"), serde_json::to_vec(&d).unwrap()));
        if let Some(Value::Array(a)) = doc.pointer(at) {
            let mut longer = a.clone();
            longer.push(a.last().cloned().unwrap_or(Value::from(0)));
            let mut d = doc.clone();
            *d.pointer_mut(at).unwrap() = Value::Array(longer);
            out.push((
                format!("{at} one entry longer"),
                serde_json::to_vec(&d).unwrap(),
            ));
        }
    }
    out
}

/// The motion bundle of the mesher (engine stage EN0, L55): damaged copies
/// of the index `motion.json` of a small example bundle go through the
/// replay, which reads the index, checks the digests, reads the mesh with
/// its weights and moves it through the cycle. Each ends in an error with
/// a code (the format MOV005, the files MOV006, a failed check MOV008) or
/// is a bundle that still passes (a damaged note, a key no reader needs);
/// never in a panic, a hang or a replay without an end.
#[cfg(feature = "hdf5")]
#[test]
fn motion_bundle_reader_survives_the_corpus() {
    use foehncraft_flow::bundle::INDEX;
    use foehncraft_flow::bundle_example::{ExampleSpec, write};
    use foehncraft_flow::replay::{self, Options};
    fn replayed(dir: PathBuf) -> anyhow::Result<()> {
        let rep = replay::run(
            &Options {
                bundle: dir,
                step: 90.0,
                check_host: true,
                ..Options::default()
            },
            &mut |_| {},
        )?;
        match rep.failure() {
            Some(d) => Err(diag::err(d)),
            None => Ok(()),
        }
    }
    let dir = scratch("motion-bundle");
    let spec = ExampleSpec {
        cells: [3, 2, 2],
        ..ExampleSpec::default()
    };
    write(&dir, &spec).unwrap();
    let d = dir.clone();
    assert_eq!(
        guarded("motion bundle, as written", move || replayed(d)),
        None
    );
    let text = std::fs::read_to_string(dir.join(INDEX)).unwrap();
    let (mut format, mut files, mut checks, mut accepted) = (0, 0, 0, 0);
    for (what, m) in json_mutations(&text) {
        std::fs::write(dir.join(INDEX), &m).unwrap();
        let d = dir.clone();
        let label = format!("motion bundle, {what}");
        match guarded(&label, move || replayed(d)).as_deref() {
            Some("MOV005") => format += 1,
            Some("MOV006") => files += 1,
            Some("MOV008") => checks += 1,
            Some(code) => panic!("{label}: the code {code}"),
            None => accepted += 1,
        }
    }
    // a directory without an index
    let empty = scratch("motion-bundle-empty");
    assert_eq!(
        guarded("motion bundle, no index", move || replayed(empty)).as_deref(),
        Some("MOV005")
    );
    assert!(
        format > 1000 && files > 10 && checks > 30,
        "{format} format errors, {files} file errors, {checks} failed replays, {accepted} \
         accepted: is the damage seen?"
    );
    // most damage is refused: what is accepted are notes and keys no
    // reader needs
    assert!(
        accepted < format / 2,
        "{accepted} of the damaged bundles were accepted"
    );
}

/// The transfer file of an event (engine stage EN1,
/// `koflcraft.motion-transfer`): damaged copies of the transfer of a small
/// example bundle with layer events go through the reader and the check
/// against the two epoch meshes that a run makes before it hands its
/// solution over. A file that is cut off, is no HDF5 file, is another
/// HDF5 file or is the transfer of another event ends in MOV009; never in
/// a panic or a hang.
#[cfg(feature = "hdf5")]
#[test]
fn transfer_file_reader_survives_the_corpus() {
    use foehncraft_flow::bundle::Bundle;
    use foehncraft_flow::bundle_example::{ExampleSpec, write};
    use foehncraft_flow::handover::{CLOSURE_LIMIT, event_closure};
    fn checked(dir: PathBuf) -> anyhow::Result<()> {
        let b = Bundle::open(&dir)?;
        let c = event_closure(&b, 0, CLOSURE_LIMIT)?;
        anyhow::ensure!(c.is_some(), "the transfer file was not found");
        Ok(())
    }
    let dir = scratch("motion-transfer");
    let spec = ExampleSpec {
        cells: [3, 2, 2],
        layers: vec![2, 3, 5],
        keep: 1,
        period: 360.0,
        ..ExampleSpec::default()
    };
    write(&dir, &spec).unwrap();
    let d = dir.clone();
    assert_eq!(
        guarded("transfer file, as written", move || checked(d)),
        None
    );
    let file = dir.join("transfer_000.h5");
    let whole = std::fs::read(&file).unwrap();
    let n = whole.len();
    let mut damaged: Vec<(String, Vec<u8>)> = Vec::new();
    damaged.push(("an empty file".into(), Vec::new()));
    for len in [1, 8, 96, 512, n / 4, n / 2, n - 512, n - 1] {
        damaged.push((
            format!("cut off after {len} of {n} bytes"),
            whole[..len].to_vec(),
        ));
    }
    damaged.push(("a text file".into(), b"transfer\n".to_vec()));
    damaged.push((
        "the index of the bundle".into(),
        std::fs::read(dir.join(foehncraft_flow::bundle::INDEX)).unwrap(),
    ));
    damaged.push((
        "an epoch mesh".into(),
        std::fs::read(dir.join("epoch_000.vtkhdf")).unwrap(),
    ));
    damaged.push((
        "the transfer of another event".into(),
        std::fs::read(dir.join("transfer_001.h5")).unwrap(),
    ));
    let count = damaged.len();
    for (what, bytes) in damaged {
        std::fs::write(&file, &bytes).unwrap();
        let d = dir.clone();
        let label = format!("transfer file, {what}");
        assert_eq!(
            guarded(&label, move || checked(d)).as_deref(),
            Some("MOV009"),
            "{label}"
        );
    }
    assert_eq!(count, 13);
    // an event without its file is no transfer either
    std::fs::remove_file(&file).unwrap();
    let b = Bundle::open(&dir).unwrap();
    assert!(event_closure(&b, 0, CLOSURE_LIMIT).unwrap().is_none());
    assert_eq!(
        diag::of_error(&b.read_transfer(0).unwrap_err()).code,
        "MOV009"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The nozzle file of an injector (`nozzle_file`, step 36 stage CV4):
/// damaged copies of the file end the case in an error with a code, or are
/// files an injector can use (a damaged note).
#[cfg(feature = "hdf5")]
#[test]
fn nozzle_file_reader_survives_the_corpus() {
    use foehncraft_particles::nozzle::{NozzleFile, NozzleRecord};
    let dir = scratch("nozzle-file");
    let mut hole = NozzleRecord {
        name: "a".into(),
        area: 3e-8,
        liquid_density: 700.0,
        mass_flow: 0.01,
        momentum_flux: 5.0,
        upstream_pressure: 1.5e8,
        downstream_pressure: 6e6,
        vapour_fraction: 0.1,
        k: Some(900.0),
        epsilon: Some(1e10),
        vapour_pressure: Some(400.0),
        averaged: [1e-5, 2e-5],
        samples: 100,
        ..Default::default()
    };
    hole.complete();
    let text = serde_json::to_string(&NozzleFile::new("corpus", vec![hole])).unwrap();
    let case = "[mesh.generate]\ntype = \"hex\"\nupper = [1.0, 1.0, 1.0]\ncells = [2, 2, 2]\n\
                [fluid]\ndensity = 1.2\nviscosity = 1.8e-5\n\
                [boundary.xmin]\ntype = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]\n\
                [boundary.xmax]\ntype = \"static-pressure-outlet\"\npressure = 1.0e5\n\
                [boundary.ymin]\ntype = \"wall\"\n[boundary.ymax]\ntype = \"wall\"\n\
                [boundary.zmin]\ntype = \"wall\"\n[boundary.zmax]\ntype = \"wall\"\n\
                [time]\ntime_step = 1e-3\nend_time = 1e-3\n\
                [spray.liquid]\nlibrary = \"n-dodecane\"\ntemperature = 343.0\n\
                [spray.breakup]\nmodel = \"kh-act\"\n\
                [[spray.injector]]\nname = \"i\"\nposition = [0.1, 0.5, 0.5]\n\
                direction = [1.0, 0.0, 0.0]\nparcels_per_second = 1000.0\n\
                nozzle_file = \"nozzle.json\"\n";
    let read = |label: &str, bytes: &[u8]| {
        std::fs::write(dir.join("nozzle.json"), bytes).unwrap();
        let d = dir.clone();
        guarded(label, move || {
            foehncraft_flow::case::FlowCase::from_toml(case, &d).map(|_| ())
        })
    };
    assert_eq!(read("nozzle file, as written", text.as_bytes()), None);
    let (mut refused, mut accepted) = (0, 0);
    for (what, m) in json_mutations(&text) {
        match read(&format!("nozzle file, {what}"), &m) {
            Some(_) => refused += 1,
            None => accepted += 1,
        }
    }
    assert!(
        refused > 100 && accepted < refused,
        "{refused} refused, {accepted} accepted: is the damage seen?"
    );
}

/// The table of the cylinder of an engine run (`engine.csv`, step 32 stage
/// EN3): a damaged copy ends `engine.report` in ENG003, or is a table with
/// other numbers.
#[test]
fn engine_table_reader_survives_the_corpus() {
    use foehncraft_flow::engine_report::{Options, run};
    let dir = scratch("engine-table");
    let mut text = String::from(
        "# format = \"foehncraft-engine\"\n# case = \"corpus\"\n# engine_speed = 1200.0\n\
         # start_angle = 180.0\n# cycle_angle = 720.0\n\
         step,time,crank_angle,volume,pressure,mass,temperature,kinetic_energy,\
         turbulent_energy,swirl_ratio,tumble_ratio,cross_tumble_ratio,closed\n",
    );
    for i in 0..=24 {
        let a = 180.0 + 60.0 * f64::from(i);
        let v = 3.0 - 2.0 * f64::to_radians(a).cos();
        text += &format!(
            "{i},{:e},{a},{v},1e5,1,300,1,0,0.1,0.2,0,{}\n",
            (a - 180.0) / 7200.0,
            u8::from(i % 12 < 6)
        );
    }
    let read = |label: &str, bytes: &[u8]| {
        std::fs::write(dir.join("engine.csv"), bytes).unwrap();
        let d = dir.clone();
        guarded(label, move || {
            run(&Options {
                run: d.clone(),
                from_cycle: 1,
                fields: true,
                out: Some(d.join("report")),
            })
            .map(|_| ())
        })
    };
    assert_eq!(read("engine table, as written", text.as_bytes()), None);
    let lines: Vec<&str> = text.lines().collect();
    let mut damaged: Vec<(String, Vec<u8>)> = vec![
        ("empty".into(), Vec::new()),
        ("invalid UTF-8".into(), {
            let mut v = text.as_bytes().to_vec();
            v.splice(0..0, [0xff, 0xfe, 0x00]);
            v
        }),
    ];
    let bad = [
        "", "x", "-1", "0", "nan", "inf", "1e999", "-1e308", "1e308", "1e-300",
    ];
    for (i, l) in lines.iter().enumerate() {
        let mut with = |what: String, line: Option<String>, twice: bool| {
            let mut v: Vec<String> = lines.iter().map(|l| l.to_string()).collect();
            match line {
                Some(l) => v[i] = l,
                None if twice => v.insert(i, l.to_string()),
                None => {
                    v.remove(i);
                }
            }
            damaged.push((format!("line {i} {what}"), v.join("\n").into_bytes()));
        };
        with("dropped".into(), None, false);
        with("twice".into(), None, true);
        with("cut".into(), Some(l[..l.len() / 2].into()), false);
        if let Some((key, _)) = l.split_once(" = ") {
            for b in bad {
                with(format!("= {b}"), Some(format!("{key} = {b}")), false);
            }
        } else if [5, 6, 18, lines.len() - 1].contains(&i) {
            let cells: Vec<&str> = l.split(',').collect();
            for k in 0..cells.len() {
                for b in bad {
                    let mut c = cells.clone();
                    c[k] = b;
                    with(format!("column {k} {b}"), Some(c.join(",")), false);
                }
            }
        }
    }
    let (mut refused, mut accepted) = (0, 0);
    for (what, m) in damaged {
        match read(&format!("engine table, {what}"), &m) {
            Some(code) => {
                assert_eq!(code, "ENG003", "{what}");
                refused += 1;
            }
            None => accepted += 1,
        }
    }
    assert!(
        refused > 150,
        "{refused} refused, {accepted} accepted: is the damage seen?"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
