//! `study.settings` (D566) from the command line: the search over solver
//! settings of a small cavity. The contracts: a budget is required, the
//! validator refuses a candidate before it costs a run, the search is the
//! same for the same seed, the front holds no dominated candidate, the
//! recommended settings are cheaper at the same answer, and the check on a
//! finer mesh runs.

use serde_json::{Value, json};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const FOEHN: &str = env!("CARGO_BIN_EXE_foehn");

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("settings_search")
        .join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A lid-driven cavity at Re = 100 on 12 x 12 cells, with the momentum
/// relaxation 0.5: slower than need be, so that the search has a gain to
/// find.
const CAVITY: &str = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.0625]
cells = [12, 12, 1]

[fluid]
density = 1.0
viscosity = 0.01

[boundary.ymax]
type = "wall"
velocity = [1.0, 0.0, 0.0]
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[solver]
tolerance = 1e-7
max_iterations = 600

[solver.momentum]
relaxation = 0.5

[output]
wall_csv = false
"#;

fn json_of(o: &Output) -> Value {
    serde_json::from_slice(&o.stdout).unwrap_or_else(|e| {
        panic!(
            "stdout is not JSON ({e}):\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        )
    })
}

/// `foehn call study.settings` with `input` on standard input.
fn call(input: &Value) -> (i32, Value) {
    let mut c = Command::new(FOEHN)
        .args(["--quiet", "call", "study.settings", "--input", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("foehn runs");
    c.stdin
        .take()
        .unwrap()
        .write_all(input.to_string().as_bytes())
        .unwrap();
    let o = c.wait_with_output().unwrap();
    let v = json_of(&o);
    (o.status.code().unwrap(), v)
}

fn case_file(d: &Path) -> String {
    let p = d.join("cavity.toml");
    std::fs::write(&p, CAVITY).unwrap();
    p.to_str().unwrap().to_owned()
}

/// The search of the tests: counted cost, so that it is the same on every
/// machine.
fn input(case: &str, out: &Path) -> Value {
    json!({
        "case": case,
        "out": out,
        "evaluations": 9,
        "population": 3,
        "seed": 4,
        "objectives": ["iterations", "deviation"],
        "accept": 1e-4,
        "parameters": [
            {"key": "solver.momentum.relaxation", "values": [0.5, 0.7, 0.9]},
            {"key": "solver.tolerance", "values": [1e-7, 1e-5, 1e-3]},
            {"key": "solver.amg_rebuild", "values": [5, 10]},
        ],
    })
}

fn dominates(a: &Value, b: &Value) -> bool {
    let (ia, ib) = (
        a["iterations"].as_f64().unwrap(),
        b["iterations"].as_f64().unwrap(),
    );
    let (da, db) = (
        a["deviation"].as_f64().unwrap(),
        b["deviation"].as_f64().unwrap(),
    );
    ia <= ib && da <= db && (ia < ib || da < db)
}

#[test]
fn a_search_needs_a_budget_and_real_keys() {
    let d = dir("refused");
    let case = case_file(&d);
    let mut i = input(&case, &d.join("out"));
    i.as_object_mut().unwrap().remove("evaluations");
    let (code, v) = call(&i);
    assert_eq!(code, 1);
    assert_eq!(v["diagnostics"][0]["code"], "TOOL008", "{v}");
    assert!(
        v["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("budget")
    );
    assert!(
        !d.join("out").join("runs").exists(),
        "nothing ran without a budget"
    );

    let mut i = input(&case, &d.join("out"));
    i["parameters"][2]["key"] = json!("solver.amg_rebild");
    let (code, v) = call(&i);
    assert_eq!(code, 1);
    assert_eq!(v["diagnostics"][0]["code"], "TOOL008", "{v}");
    assert!(
        v["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("solver.amg_rebild")
    );
    assert!(!d.join("out").join("runs").join("reference").exists());

    let mut i = input(&case, &d.join("out"));
    i["objectives"] = json!(["deviation"]);
    let (code, v) = call(&i);
    assert_eq!((code, &v["diagnostics"][0]["code"]), (1, &json!("TOOL008")));
}

#[test]
fn the_search_finds_cheaper_settings_with_the_same_answer() {
    let d = dir("search");
    let case = case_file(&d);
    let out = d.join("out");
    let (code, v) = call(&input(&case, &out));
    assert_eq!(code, 0, "{v}");
    let r = &v["result"];
    assert_eq!(r["format"], "foehncraft.settings-search");
    assert_eq!(r["objectives"], json!(["iterations", "deviation"]));
    let cands = r["candidates"].as_array().unwrap();
    // the baseline and at most the budget
    assert_eq!(cands[0]["origin"], "baseline");
    assert_eq!(cands[0]["status"], "ok");
    assert!(cands[0]["set"].as_array().unwrap().is_empty());
    assert!(cands.len() <= 1 + 9, "{}", cands.len());
    assert!(cands.len() >= 1 + 5, "{}", cands.len());
    // no design twice
    let mut designs: Vec<String> = cands.iter().map(|c| c["design"].to_string()).collect();
    designs.sort();
    designs.dedup();
    assert_eq!(designs.len(), cands.len());
    // every candidate one setting away from the baseline is in the table
    // of effects
    let effects = r["effects"].as_array().unwrap();
    assert_eq!(effects.len(), 5, "{effects:?}");
    assert!(effects.iter().all(|e| e["status"] == "ok"));
    // the looser stopping tolerance is cheaper and deviates more
    let loose = effects
        .iter()
        .find(|e| e["key"] == "solver.tolerance" && e["value"] == "0.001")
        .unwrap();
    assert!(loose["cost_change"].as_f64().unwrap() < -0.2);
    assert!(loose["deviation"].as_f64().unwrap() > cands[0]["deviation"].as_f64().unwrap());

    // the front: nothing on it is dominated by a candidate that ran
    let front: Vec<&Value> = r["front"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| &cands[i.as_u64().unwrap() as usize])
        .collect();
    assert!(!front.is_empty());
    let floor = 0.01 * r["threshold"].as_f64().unwrap();
    let clamp = |c: &Value| {
        json!({
            "iterations": c["iterations"],
            "deviation": c["deviation"].as_f64().unwrap().max(floor),
        })
    };
    for f in &front {
        for c in cands.iter().filter(|c| c["status"] == "ok") {
            assert!(
                !dominates(&clamp(c), &clamp(f)),
                "candidate {} dominates {} on the front",
                c["id"],
                f["id"]
            );
        }
    }

    // recommended: fewer iterations than the case as it is, same answer
    let rec = &r["recommended"];
    let id = rec["candidate"].as_u64().unwrap() as usize;
    assert!(id > 0);
    assert!(rec["gain"].as_f64().unwrap() > 0.2, "{rec}");
    assert!(rec["deviation"].as_f64().unwrap() <= r["threshold"].as_f64().unwrap());
    assert!(cands[id]["iterations"].as_u64().unwrap() < cands[0]["iterations"].as_u64().unwrap());
    assert_eq!(r["verdict"], "faster-settings");
    assert_eq!(r["passed"], true);
    // the higher relaxation is part of it (0.5 is slow for this cavity)
    assert!(
        rec["set"].as_array().unwrap().iter().any(|s| s
            .as_str()
            .unwrap()
            .starts_with("solver.momentum.relaxation=")),
        "{rec}"
    );

    // the files, and the run of the recommended settings by hand gives its
    // iterations
    for f in ["settings.json", "settings.md", "front.csv", "front.svg"] {
        assert!(out.join(f).exists(), "{f}");
    }
    let stored: Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("settings.json")).unwrap()).unwrap();
    assert_eq!(&stored["front"], &r["front"]);
    let md = std::fs::read_to_string(out.join("settings.md")).unwrap();
    assert!(md.contains("## Pareto front") && md.contains("## Effect of one setting alone"));
    let mut args = vec![
        "--json".to_owned(),
        "--quiet".to_owned(),
        "flow".to_owned(),
        case.clone(),
        "--out".to_owned(),
        d.join("by-hand").to_str().unwrap().to_owned(),
    ];
    for s in rec["set"].as_array().unwrap() {
        args.push("--set".into());
        args.push(s.as_str().unwrap().into());
    }
    let o = Command::new(FOEHN).args(&args).output().unwrap();
    let hand = json_of(&o);
    assert_eq!(
        hand["solves"][0]["iterations"], cands[id]["iterations"],
        "the recommended overrides are the candidate's run"
    );

    // the same seed gives the same search, another seed may not
    let (_, again) = call(&input(&case, &d.join("again")));
    let key = |v: &Value| -> Vec<Value> {
        v["result"]["candidates"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| json!([c["design"], c["iterations"], c["deviation"], c["rank"]]))
            .collect()
    };
    assert_eq!(key(&v), key(&again));
    assert_eq!(v["result"]["front"], again["result"]["front"]);
}

#[test]
fn the_validator_refuses_before_a_run_and_the_finer_mesh_is_checked() {
    let d = dir("validator");
    let case = case_file(&d);
    let out = d.join("out");
    let mut i = input(&case, &out);
    // 1.5 is outside the range of a relaxation factor: no run for it
    i["parameters"] = json!([
        {"key": "solver.momentum.relaxation", "values": [0.5, 0.9, 1.5]},
    ]);
    i["evaluations"] = json!(4);
    i["transfer"] = json!(["verification.levels=[1]"]);
    let (code, v) = call(&i);
    assert_eq!(code, 0, "{v}");
    let r = &v["result"];
    let cands = r["candidates"].as_array().unwrap();
    let bad = cands
        .iter()
        .find(|c| c["set"] == json!(["solver.momentum.relaxation=1.5"]))
        .expect("the candidate is recorded");
    assert_eq!(bad["status"], "invalid");
    assert!(bad["note"].as_str().unwrap().starts_with("CASE"), "{bad}");
    assert!(bad["dir"].is_null());
    assert_eq!(r["spent"]["refused"], 1);
    assert!(
        !out.join("runs")
            .join(format!("c{:03}", bad["id"].as_u64().unwrap()))
            .exists()
    );

    // 0.9 is recommended, and it holds on 24 x 24 cells
    assert_eq!(
        r["recommended"]["set"],
        json!(["solver.momentum.relaxation=0.9"])
    );
    let t = &r["transfer"];
    assert_eq!(t["baseline"]["cells"], 576);
    assert_eq!(t["recommended"]["status"], "ok");
    assert!(t["gain"].as_f64().unwrap() > 0.2, "{t}");
    assert_eq!(t["holds"], true);
    assert_eq!(r["verdict"], "confirmed");
    assert_eq!(r["passed"], true);
}

#[test]
fn the_command_reads_a_search_file() {
    let d = dir("command");
    let case = case_file(&d);
    let file = d.join("search.toml");
    std::fs::write(
        &file,
        format!(
            r#"
[search]
case = "{case}"
evaluations = 2
objectives = ["iterations", "deviation"]

[[search.parameters]]
key = "solver.momentum.relaxation"
values = [0.5, 0.9]
"#
        ),
    )
    .unwrap();
    let o = Command::new(FOEHN)
        .args([
            "--json",
            "--quiet",
            "study",
            "settings",
            file.to_str().unwrap(),
            "--out",
            d.join("out").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(o.status.success());
    let v = json_of(&o);
    assert_eq!(v["format"], "foehncraft.settings-search");
    assert_eq!(v["candidates"].as_array().unwrap().len(), 2);
    assert_eq!(v["recommended"]["candidate"], 1);

    // a search file with an unknown field is refused with its name
    std::fs::write(&file, "[search]\ncase = \"x.toml\"\nevaluation = 2\n").unwrap();
    let o = Command::new(FOEHN)
        .args([
            "--json",
            "--quiet",
            "study",
            "settings",
            file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stdout).contains("TOOL008"));
}

#[test]
fn a_gain_from_stopping_earlier_is_named() {
    let d = dir("stopping");
    let case = case_file(&d);
    let mut i = input(&case, &d.join("out"));
    // only the stopping tolerance: whatever is cheaper stops earlier
    i["parameters"] = json!([
        {"key": "solver.tolerance", "values": [1e-7, 1e-5]},
    ]);
    i["evaluations"] = json!(2);
    i["accept"] = json!(1e-2);
    let (code, v) = call(&i);
    assert_eq!(code, 0, "{v}");
    let r = &v["result"];
    assert_eq!(
        r["recommended"]["set"],
        json!(["solver.tolerance=0.00001"]),
        "{}",
        r["candidates"]
    );
    // nothing is left with the stopping test of the case, and the result
    // says so
    assert!(r["same_stopping"].is_null(), "{r}");
    let limits = r["limitations"].to_string();
    assert!(limits.contains("stop the run earlier"), "{limits}");
    assert!(
        limits.contains("no candidate beats the case as it is"),
        "{limits}"
    );
    let md = std::fs::read_to_string(d.join("out").join("settings.md")).unwrap();
    assert!(md.contains("These settings stop the run earlier."));

    // with the relaxation as well, the gain at the stopping test of the
    // case is reported beside the recommended settings
    let (code, v) = call(&input(&case, &d.join("both")));
    assert_eq!(code, 0, "{v}");
    let r = &v["result"];
    let stops = |x: &Value| {
        x["set"]
            .as_array()
            .unwrap()
            .iter()
            .any(|s| s.as_str().unwrap().starts_with("solver.tolerance="))
    };
    if stops(&r["recommended"]) {
        let same = &r["same_stopping"];
        assert!(!stops(same), "{same}");
        assert!(same["gain"].as_f64().unwrap() <= r["recommended"]["gain"].as_f64().unwrap());
        assert!(same["gain"].as_f64().unwrap() > 0.2, "{same}");
    } else {
        assert!(r["same_stopping"].is_null());
    }
    // a counted cost has no noise
    assert_eq!(r["noise"], 0.0);
}

#[test]
fn a_case_that_does_not_hold_on_the_finer_mesh_confirms_nothing() {
    let d = dir("unsound");
    let case = case_file(&d);
    let mut i = input(&case, &d.join("out"));
    i["parameters"] = json!([
        {"key": "solver.momentum.relaxation", "values": [0.5, 0.9]},
    ]);
    i["evaluations"] = json!(2);
    // on the finer mesh the case as it is gets 20 iterations only: it does
    // not converge there
    i["transfer"] = json!(["verification.levels=[1]", "solver.max_iterations=20"]);
    let (code, v) = call(&i);
    assert_eq!(code, 0, "{v}");
    let r = &v["result"];
    assert_eq!(
        r["recommended"]["set"],
        json!(["solver.momentum.relaxation=0.9"])
    );
    let t = &r["transfer"];
    assert_eq!(t["baseline"]["status"], "not-converged", "{t}");
    assert_eq!(t["holds"], false);
    assert_eq!(r["verdict"], "not-confirmed");
    assert_eq!(r["passed"], false);
    assert!(
        r["limitations"]
            .to_string()
            .contains("nothing is confirmed on that mesh"),
        "{}",
        r["limitations"]
    );
}
