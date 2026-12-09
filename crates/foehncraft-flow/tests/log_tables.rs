//! `flow.log` can be read back (D425 part 4): the line
//! ` %FOEHN-I-LOG, table layout 1` after the banner, and the tables taken
//! apart as docs/interfaces.md ("Reading flow.log") says give the values of
//! `residuals.csv`, `history.csv` and `monitors.csv` at the logged
//! iterations and steps, to the digits printed.
#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "foehncraft_logtables_{name}_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// The rows of the tables of a log, keyed by the counter (`Iter`, `Step`),
/// each a map from the column name to its text: the reader of
/// docs/interfaces.md, layout 1.
fn read_log(text: &str) -> BTreeMap<usize, BTreeMap<String, String>> {
    assert!(
        text.lines().any(|l| l == " %FOEHN-I-LOG, table layout 1"),
        "no layout line"
    );
    let mut rows = BTreeMap::new();
    let mut header: Option<&str> = None;
    let mut names: Vec<String> = Vec::new();
    // in the table of the outer iterations of one step (`Outer`), up to
    // the next blank line
    let mut outer = false;
    for l in text.lines() {
        let first = l.split_whitespace().next().unwrap_or("");
        if first == "Iter" || first == "Step" {
            header = Some(l);
            names.clear();
            outer = false;
            continue;
        }
        if first == "Outer" {
            outer = true;
            continue;
        }
        if first.is_empty() {
            outer = false;
            continue;
        }
        let Some(h) = header else { continue };
        if outer || first.parse::<usize>().is_err() {
            continue;
        }
        // the values hold no spaces: their ends are the column ends, the
        // name of a column the header text between two ends
        let mut ends = Vec::new();
        let mut cells = Vec::new();
        let mut at = 0;
        for tok in l.split_whitespace() {
            let start = l[at..].find(tok).unwrap() + at;
            at = start + tok.len();
            ends.push(at);
            cells.push(tok.to_string());
        }
        if names.len() != ends.len() {
            let mut from = 0;
            names = ends
                .iter()
                .map(|&e| {
                    let n = h.get(from..e.min(h.len())).unwrap_or("").trim().to_string();
                    from = e;
                    n
                })
                .collect();
        }
        let row: BTreeMap<String, String> = names.iter().cloned().zip(cells).collect();
        rows.insert(first.parse().unwrap(), row);
    }
    rows
}

/// The rows of a CSV table by their first column.
fn csv(path: &Path) -> (Vec<String>, BTreeMap<usize, Vec<f64>>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head = lines
        .next()
        .unwrap()
        .split(',')
        .map(str::to_string)
        .collect();
    let rows = lines
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|v| v.parse().unwrap()).collect();
            (v[0] as usize, v)
        })
        .collect();
    (head, rows)
}

/// `log` (printed with 2 or 3 decimals) is `exact`.
fn close(log: &str, exact: f64) {
    let v: f64 = log.parse().unwrap();
    assert!(
        (v - exact).abs() <= 5.1e-3 * exact.abs() + 1e-300,
        "log {log} file {exact}"
    );
}

#[test]
fn the_steady_log_gives_the_residuals_and_monitors() {
    let d = out("steady");
    let c = FlowCase::from_toml(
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
max_iterations = 60
log_every = 5
[[monitor]]
name = "lid_drag"
quantity = "force"
boundaries = ["ymax"]
[[monitor]]
name = "mean_speed"
quantity = "volume_average"
field = "speed"
zone = "fluid"
[log]
columns = ["residual.momentum", "residual.continuity", "monitor.lid_drag", "monitor.mean_speed"]
[output]
vtkhdf = false
wall_csv = false
"#,
        Path::new("."),
    )
    .unwrap();
    run(&c, "cavity", &d, |_| {}).unwrap();
    let log = read_log(&std::fs::read_to_string(d.join("flow.log")).unwrap());
    let (rh, res) = csv(&d.join("residuals.csv"));
    let (mh, mon) = csv(&d.join("monitors.csv"));
    let col = |h: &[String], n: &str| h.iter().position(|c| c == n).unwrap();
    assert_eq!(log.len(), 13, "iterations 1, 5, ..., 60");
    for (it, row) in &log {
        close(&row["ResU"], res[it][col(&rh, "momentum_x")]);
        close(&row["ResM"], res[it][col(&rh, "continuity")]);
        let m = &mon[it];
        let f = (m[col(&mh, "lid_drag.x")].powi(2)
            + m[col(&mh, "lid_drag.y")].powi(2)
            + m[col(&mh, "lid_drag.z")].powi(2))
        .sqrt();
        close(&row["lid_drag"], f);
        close(&row["mean_speed"], m[col(&mh, "mean_speed")]);
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn the_transient_log_gives_the_history() {
    let d = out("transient");
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow/cylinder_re100_short.toml");
    let c = FlowCase::from_file_with(
        &p,
        &[
            "time.steps=6".to_string(),
            "time.end_time=1e9".to_string(),
            "solver.log_every=2".to_string(),
        ],
    )
    .unwrap();
    run(&c, "cylinder", &d, |_| {}).unwrap();
    let log = read_log(&std::fs::read_to_string(d.join("flow.log")).unwrap());
    let (h, hist) = csv(&d.join("history.csv"));
    let col = |n: &str| h.iter().position(|c| c == n).unwrap();
    assert_eq!(log.keys().copied().collect::<Vec<_>>(), [1, 2, 4, 6]);
    for (s, row) in &log {
        // the names with a unit and a space are whole
        close(&row["Time [s]"], hist[s][col("time")]);
        close(&row["ResU"], hist[s][col("momentum_x")]);
        assert_eq!(row["CG"].parse::<f64>().unwrap(), hist[s][col("cg")]);
    }
    let _ = std::fs::remove_dir_all(&d);
}
