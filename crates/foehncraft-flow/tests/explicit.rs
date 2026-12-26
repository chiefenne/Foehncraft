//! The explicit path of the compressible form (relief valve plan, stage
//! RV6): the exact Riemann solution, the Chapman-Jouguet detonation, a
//! uniform gas on a moving mesh, the ledger, restarts and the refusals.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::explicit::Summary;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

/// A case of the catalogue with some of its text replaced.
fn text(file: &str, changes: &[(&str, &str)]) -> String {
    let mut s = std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n");
    for (a, b) in changes {
        assert!(s.contains(a), "{file} has no {a:?}");
        s = s.replace(a, b);
    }
    s
}

fn folder(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_explicit_{name}_{}", std::process::id()))
}

fn solve(text: &str, dir: &Path) -> (FlowReport, Summary) {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let rep = run(&case, "explicit", dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = rep.solves[0].explicit.clone().unwrap();
    (rep, s)
}

/// A shock at Mach 4.8 lies on the exact Riemann solution, with the first
/// order of a jump. The distance depends on where in its cell the shock
/// stands at the end, which makes a single halving uneven (1.4 and 2.8 in
/// turn); two halvings give the factor of 4 (3.9 measured).
#[test]
fn a_strong_shock_lies_on_the_exact_solution() {
    let mut last = None;
    for n in [200, 800] {
        let dir = folder(&format!("mach5_{n}"));
        let (_, s) = solve(
            &text(
                "shock_tube_mach5.toml",
                &[("cells = [400, 1, 1]", &format!("cells = [{n}, 1, 1]"))],
            ),
            &dir,
        );
        let e = s.exact.unwrap();
        assert!(s.mass_defect.abs() < 1e-12 && s.energy_defect.abs() < 1e-12);
        if let Some(b) = last {
            let r: f64 = b / e.velocity;
            assert!(r > 3.4, "{b} to {}", e.velocity);
            assert!(
                e.density < 0.001 && e.velocity < 0.002 && e.pressure < 0.001,
                "{e:?}"
            );
        }
        last = Some(e.velocity);
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The front runs at the Chapman-Jouguet speed of its gas.
#[test]
fn a_detonation_runs_at_the_chapman_jouguet_speed() {
    let dir = folder("tube");
    let (_, s) = solve(
        &text(
            "detonation_tube.toml",
            &[
                ("cells = [800, 1, 1]", "cells = [400, 1, 1]"),
                ("point = [1.99875,", "point = [1.7525,"),
                ("point = [1.0,", "point = [1.2525,"),
            ],
        ),
        &dir,
    );
    let cj = s.chapman_jouguet.unwrap();
    // the arrival of the shock at the two probes
    let rows = std::fs::read_to_string(dir.join("probes.csv")).unwrap();
    let arrival = |column: usize| -> f64 {
        rows.lines()
            .skip(1)
            .map(|l| {
                l.split(',')
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .find(|r| r[column] > 5.0e5)
            .map(|r| r[1])
            .unwrap()
    };
    let speed = 0.5 / (arrival(10) - arrival(5));
    assert!(
        (speed / cj.speed - 1.0).abs() < 0.015,
        "{speed} {}",
        cj.speed
    );
    assert!(s.mass_defect.abs() < 1e-12 && s.energy_defect.abs() < 1e-12);
    // the wave burns by its ignition; the flame closure takes the tenth
    // that burns in the smeared front before the induction is over
    assert!(s.ledger.burnt_by_ignition > 5.0 * s.ledger.burnt_by_flame);
    let _ = std::fs::remove_dir_all(&dir);
}

const MOVING: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.1]
cells = [16, 16, 1]
[materials.gas]
kind = "gas"
description = "air"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas" }
specific_heat = 1005.0
conductivity = 0.026
viscosity = 1.8e-5
[fluid]
material = "gas"
temperature = 300.0
operating_pressure = 101325.0
[flow]
convection = true
[energy]
initial = 300.0
density = "compressible"
[compressible]
method = "explicit"
[initial]
pressure = 101325.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[time]
time_step = 1e-6
end_time = 2e-3
[mesh_motion]
displacement = ["0.05*sin(2*pi*x)*sin(pi*y)*sin(800*t)", "0.04*sin(pi*x)*sin(2*pi*y)*sin(800*t)", 0.0]
[[output.probes]]
name = "a"
point = [0.3, 0.7, 0.05]
"#;

/// Gas at rest does not notice that the mesh inside it moves.
#[test]
fn a_moving_mesh_leaves_gas_at_rest_alone() {
    let dir = folder("moving");
    let (rep, s) = solve(MOVING, &dir);
    let m = rep.solves[0]
        .transient
        .as_ref()
        .unwrap()
        .mesh_motion
        .clone()
        .unwrap();
    assert!(m.volume_ratio_max > 1.1, "the mesh moved: {m:?}");
    assert!((s.peak_pressure.0 / 101_325.0 - 1.0).abs() < 1e-10, "{s:?}");
    assert!(s.mass_defect.abs() < 1e-13 && s.energy_defect.abs() < 1e-13);
    let probe = std::fs::read_to_string(dir.join("probes.csv")).unwrap();
    let last: Vec<f64> = probe
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|v| v.parse().unwrap())
        .collect();
    assert!(last[2].abs() < 1e-8 && last[3].abs() < 1e-8, "{last:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The container with its plate: a run in two parts ends with the bits of
/// one run, on one thread or several.
#[cfg(feature = "hdf5")]
#[test]
fn a_restart_and_the_threads_leave_the_bits() {
    let base = |end: &str, more: &str| {
        let mut t = text(
            "hydrogen_container_detonation.toml",
            &[
                ("cells = [300, 182, 1]", "cells = [60, 44, 1]"),
                ("cells = 120\n", "cells = 24\n"),
                ("cells = 6\n", "cells = 2\n"),
                ("cells = 50\n", "cells = 12\n"),
                ("end_time = 0.012", &format!("end_time = {end}")),
                ("fields_interval = 2.0e-4", ""),
                // the plate under a pressure that lifts it in the run
                ("preload = 1.2e4", "preload = 1.0e3"),
            ],
        );
        t += "\n[run]\nrestart_times = [0.0015]\n";
        t += more;
        t
    };
    let dirs: Vec<PathBuf> = ["one", "two", "threads"]
        .iter()
        .map(|n| folder(n))
        .collect();
    let (rep, _) = solve(&base("0.003", ""), &dirs[0]);
    let lift = rep.solves[0]
        .transient
        .as_ref()
        .and_then(|t| t.mesh_motion.as_ref())
        .and_then(|m| m.body.as_ref())
        .unwrap()
        .lift_max;
    assert!(lift > 1e-3, "the plate lifts: {lift}");
    let file = std::fs::read_dir(&dirs[0])
        .unwrap()
        .map(|e| e.unwrap().path())
        .find(|p| {
            p.file_name()
                .is_some_and(|n| n.to_string_lossy().starts_with("restart_"))
        })
        .unwrap();
    solve(
        &base(
            "0.003",
            &format!("restart = {:?}\n", file.display().to_string()),
        ),
        &dirs[1],
    );
    solve(&base("0.003", "threads = 1\n"), &dirs[2]);
    let last = |d: &Path, file: &str| {
        let s = std::fs::read_to_string(d.join(file)).unwrap();
        s.lines().last().unwrap().to_string()
    };
    for d in &dirs[1..] {
        for f in ["history.csv", "probes.csv", "body_relief_plate.csv"] {
            assert_eq!(last(&dirs[0], f), last(d, f), "{f}");
        }
    }
    // the events of the whole run, also those before the restart file
    let events = |d: &Path| {
        let s = std::fs::read_to_string(d.join("flow.json")).unwrap();
        let v: serde_json::Value = serde_json::from_str(&s).unwrap();
        let e = &v["solves"][0]["explicit"];
        let (p, i, x) = (&e["peak_pressure"], &e["first_ignition"], &e["detonation"]);
        assert!(p.is_array() && i.is_array(), "{e}");
        (p.clone(), i.clone(), x.clone())
    };
    assert_eq!(events(&dirs[0]), events(&dirs[1]));
    for d in &dirs {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// What the path does not do is refused with its key.
#[test]
fn the_explicit_path_says_what_it_does_not_run() {
    let refused = |t: &str| -> String {
        match FlowCase::from_toml(t, &cases()) {
            Err(e) => format!("{e:#}"),
            Ok(c) => {
                let Err(e) = run(&c, "refused", &folder("refused"), |_| {}) else {
                    panic!("a case that should be refused has run");
                };
                format!("{e:#}")
            }
        }
    };
    for (add, what) in [
        ("[turbulence]\nmodel = \"k-omega-sst\"\n", "turbulence"),
        ("[run]\nbackend = \"cuda\"\n", "GPU"),
        ("[gravity]\nacceleration = [0.0, -9.81, 0.0]\n", ""),
    ] {
        let e = refused(&format!("{MOVING}\n{add}"));
        assert!(e.contains(what), "{add}: {e}");
    }
    let e = refused(&MOVING.replace("method = \"explicit\"", "courant = 0.5"));
    assert!(e.contains("courant"), "{e}");
    let e = refused(&MOVING.replace(
        "method = \"explicit\"",
        "method = \"explicit\"\ncourant = 2.0",
    ));
    assert!(e.contains("courant"), "{e}");
    // a detonation belongs to it
    let e = refused(&text(
        "detonation_tube.toml",
        &[("[compressible]\nmethod = \"explicit\"\n", "")],
    ));
    assert!(e.contains("detonation"), "{e}");
}
