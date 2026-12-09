//! The header of every CSV table (D425, layout version 2): the comment
//! lines before the header row are TOML once the leading `# ` is taken
//! off; `[columns]` names every column of the header row, in its order,
//! and every unit is one of `csvhead::UNITS`. The tables of a few short
//! example runs are checked: steady with the energy equation, lines and
//! walls; transient conjugate heat transfer with probes and the heat
//! balance; transient flow around a cylinder with the forces and the
//! coefficients; two rotors with torque and power.
#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::csvhead::{UNITS, split};
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_csvhead_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn example(file: &str, sets: &[&str]) -> FlowCase {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow")
        .join(file);
    let sets: Vec<String> = sets.iter().map(|s| (*s).to_string()).collect();
    FlowCase::from_file_with(&p, &sets).unwrap()
}

/// The keys of `[columns]` in the order of the text.
fn column_keys(toml: &str) -> Vec<String> {
    let mut on = false;
    let mut keys = Vec::new();
    for l in toml.lines() {
        if l.trim() == "[columns]" {
            on = true;
            continue;
        }
        if !on || l.trim().is_empty() || l.starts_with('#') {
            continue;
        }
        let k = l.split(" = {").next().unwrap().trim_end();
        let k: toml::Value = toml::from_str(&format!("{k} = 0"))
            .map(|t: toml::Table| toml::Value::String(t.keys().next().unwrap().clone()))
            .unwrap_or_else(|e| panic!("key {k}: {e}"));
        keys.push(k.as_str().unwrap().to_string());
    }
    keys
}

/// Checks every table of `dir`; returns the files checked.
fn check_tables(dir: &Path) -> Vec<String> {
    let mut checked = Vec::new();
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "csv"))
        .collect();
    files.sort();
    for p in files {
        let text = std::fs::read_to_string(&p).unwrap();
        let file = p.file_name().unwrap().to_string_lossy().to_string();
        assert!(
            text.starts_with("# format = \"foehncraft-"),
            "{file}: no version 2 header"
        );
        let (toml, row) = split(&text);
        let row = row.unwrap_or_else(|| panic!("{file}: no header row"));
        let head: toml::Table =
            toml::from_str(&toml).unwrap_or_else(|e| panic!("{file}: not TOML: {e}\n{toml}"));
        assert_eq!(head["version"].as_integer(), Some(2), "{file}");
        assert!(head["case"].as_str().is_some(), "{file}");
        let names: Vec<&str> = row.split(',').collect();
        assert_eq!(
            column_keys(&toml),
            names,
            "{file}: [columns] against the header row"
        );
        assert_eq!(head["index"].as_str(), Some(names[0]), "{file}");
        let cols = head["columns"].as_table().unwrap();
        assert_eq!(cols.len(), names.len(), "{file}: a column name twice");
        for n in &names {
            let c = cols[*n].as_table().unwrap();
            let group = c["group"].as_str().unwrap();
            assert_ne!(group, "unknown", "{file}: column {n} has no rule");
            assert!(!c["label"].as_str().unwrap().is_empty(), "{file}: {n}");
            if let Some(u) = c.get("unit") {
                let u = u.as_str().unwrap();
                assert!(UNITS.contains(&u), "{file}: unit {u} of {n} is not known");
            }
        }
        // the data rows have as many fields as the header row
        for l in text.lines().skip_while(|l| l.starts_with('#')).skip(1) {
            assert_eq!(l.split(',').count(), names.len(), "{file}: {l}");
        }
        checked.push(file);
    }
    checked
}

#[test]
fn every_table_has_a_toml_header_matching_its_columns() {
    let runs: [(&str, &str, &[&str]); 4] = [
        (
            "energy",
            "cavity_re100_energy.toml",
            &["solver.max_iterations=20", "output.wall_csv=true"],
        ),
        (
            "cht",
            "cht_heated_wall_transient.toml",
            &["time.steps=3", "time.end_time=1e9"],
        ),
        (
            "cylinder",
            "cylinder_re100_short.toml",
            &["time.steps=3", "time.end_time=1e9"],
        ),
        (
            "rotors",
            "couette_two_rotors.toml",
            &["solver.max_iterations=10"],
        ),
    ];
    let mut all = Vec::new();
    for (name, file, sets) in runs {
        let d = out(name);
        run(&example(file, sets), name, &d, |_| {}).unwrap();
        let checked = check_tables(&d);
        assert!(!checked.is_empty(), "{name}: no table");
        all.extend(checked);
        let _ = std::fs::remove_dir_all(&d);
    }
    for t in [
        "residuals.csv",
        "balance.csv",
        "boundaries.csv",
        "history.csv",
        "heat.csv",
        "probes.csv",
        "forces.csv",
    ] {
        assert!(all.iter().any(|f| f == t), "{t} not written: {all:?}");
    }
}
