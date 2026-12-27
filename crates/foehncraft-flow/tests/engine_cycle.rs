//! The engine frame (engine stage EN3, L55): the keys of `[engine]` in
//! degrees of crank angle against those of `[time]`; the crank angle in the
//! tables; swirl and tumble of a solid rotation, exact; the report of a
//! closed compression against the isentrope; `engine.csv` of a continued
//! run, byte for byte; the phase average of field files with known values;
//! and `engine.estimate` against the areas and the crank law.

use foehncraft_flow::case::FlowCase;
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

/// `engine_piston_bundle.toml` with `keys` in `[engine]` and `time` as the
/// lines of `[time]` after the scheme.
fn piston(keys: &str, time: &str) -> String {
    let t = text("engine_piston_bundle.toml");
    let e = "speed = 1200.0 ";
    assert!(t.contains(e), "the case no longer gives its speed so");
    let i = t.find("time_step = ").unwrap();
    let j = t[i..].find("\n\n").unwrap() + i + 1;
    assert!(
        t[i..j].contains("end_time"),
        "the case no longer gives its time so"
    );
    format!("{}{time}{}", &t[..i], &t[j..]).replace(e, &format!("{keys}\n{e}"))
}

fn read(t: &str) -> anyhow::Result<FlowCase> {
    FlowCase::from_toml(t, &cases())
}

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs())
}

/// At 1200 rev/min a degree is 1/7200 s: the step, the end and the times of
/// the field files follow from the keys in degrees.
#[test]
fn keys_in_degrees_are_those_of_the_time() {
    let c = read(&piston(
        "cycles = 1.5\nstep_angle = 0.5\nfields_angle_interval = 90.0\nfields_angles = [360.0, 372.0]",
        "",
    ))
    .unwrap();
    let t = c.time.unwrap();
    assert!(same(t.time_step, 0.5 / 7200.0), "{}", t.time_step);
    assert!(same(t.end_time.unwrap(), 1080.0 / 7200.0));
    // from 180 to 1260 degrees: the multiples of 90 after the start, and
    // 372 and 1092 degrees (360 is a multiple of 90)
    let angles: Vec<f64> = (c.output.fields_times.iter())
        .map(|t| (1e6 * (180.0 + 7200.0 * t)).round() / 1e6)
        .collect();
    let mut want: Vec<f64> = (3..=14).map(|k| 90.0 * f64::from(k)).collect();
    want.extend([372.0, 1092.0]);
    want.sort_by(f64::total_cmp);
    assert_eq!(angles, want);
    // the end by its angle; the same value in both ways is no conflict
    let c = read(&piston(
        "end_angle = 540.0\nstep_angle = 0.5",
        "end_time = 0.05\n",
    ))
    .unwrap();
    assert!(same(c.time.unwrap().end_time.unwrap(), 0.05));
}

/// ENG001 for keys that contradict each other or are out of range.
#[test]
fn contradictions_and_bad_ranges_are_refused() {
    let time = "time_step = 2.5e-4\nend_time = 0.05\n";
    for (keys, time) in [
        ("step_angle = 1.0", time),
        ("cycles = 1.0", time),
        ("cycles = 1.0\nend_angle = 900.0\nstep_angle = 1.0", ""),
        ("end_angle = 100.0\nstep_angle = 1.0", ""),
        ("cycles = 0.0\nstep_angle = 1.0", ""),
        ("cycles = 1.0\nstep_angle = -1.0", ""),
        ("cycles = 1.0\nstep_angle = nan", ""),
        (
            "cycles = 1.0\nstep_angle = 1.0\nfields_angle_interval = 1e-9",
            "",
        ),
        (
            "cylinder = { origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 0.0] }",
            time,
        ),
        (
            "cylinder = { origin = [0.0, 0.0, 0.0], axis = [1.0, 0.0, 0.0], \
             tumble_axis = [2.0, 0.0, 0.0] }",
            time,
        ),
    ] {
        let e = read(&piston(keys, time)).expect_err(keys);
        assert_eq!(diag::of_error(&e).code, "ENG001", "{keys}: {e:#}");
    }
}

#[cfg(feature = "hdf5")]
mod with_meshes {
    use super::*;
    use foehncraft_flow::case::{FlowReport, run};
    use foehncraft_flow::engine::BuildInfo;
    use foehncraft_flow::engine_estimate;
    use foehncraft_flow::engine_report::{self, Options};

    /// The cylinder of the bundle `piston_box`: the head at x = 0.
    const BOX: &str = "cylinder = { origin = [0.0, 0.043, 0.043], axis = [1.0, 0.0, 0.0], \
                       tumble_axis = [0.0, 1.0, 0.0] }";

    fn scratch(tag: &str) -> PathBuf {
        let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("engine-cycle-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn ran(text: &str, dir: &Path) -> FlowReport {
        let c = read(text).unwrap_or_else(|e| panic!("{e:#}"));
        run(&c, "engine", dir, |_| {}).unwrap_or_else(|e| panic!("{e:#}"))
    }

    /// The columns `names` of a table, row by row.
    fn columns(path: &Path, names: &[&str]) -> Vec<Vec<f64>> {
        let t = std::fs::read_to_string(path).unwrap();
        let mut lines = t.lines().skip_while(|l| l.starts_with('#'));
        let head: Vec<&str> = lines.next().unwrap().split(',').collect();
        let at: Vec<usize> = (names.iter())
            .map(|n| {
                (head.iter().position(|h| h == n))
                    .unwrap_or_else(|| panic!("{}: no column {n}", path.display()))
            })
            .collect();
        lines
            .map(|l| {
                let v: Vec<&str> = l.split(',').collect();
                at.iter().map(|&i| v[i].parse().unwrap()).collect()
            })
            .collect()
    }

    /// Gas that turns like a solid body with the angular velocity Ω has the
    /// ratios Ω·e/ω_crank about the three axes, to round-off, whatever its
    /// mean velocity; every table of the run has the crank angle.
    #[test]
    fn a_solid_rotation_has_its_swirl_and_tumble_ratio() {
        let dir = scratch("rotation");
        // Ω = (30, −20, 10) rad/s about a point off the centre
        let t = piston(
            &format!("cycles = 0.0027777777777777779\nstep_angle = 1.0\n{BOX}"),
            "",
        ) + "\n[initial]\nvelocity = [\"-20*(z-0.03) - 10*(y-0.05)\", \"10*(x-0.02) - 30*(z-0.03)\", \
             \"30*(y-0.05) + 20*(x-0.02)\"]\n";
        ran(&t, &dir);
        let r = columns(
            &dir.join("engine.csv"),
            &[
                "step",
                "crank_angle",
                "swirl_ratio",
                "tumble_ratio",
                "cross_tumble_ratio",
                "volume",
                "pressure",
                "mass",
                "closed",
            ],
        );
        assert_eq!(r.len(), 3, "the start and two steps");
        let omega = 1200.0 * std::f64::consts::PI / 30.0;
        // (the swirl axis is that of the box, so the mean velocity does not
        // count there either)
        for (k, want) in [(2, 30.0), (3, -20.0), (4, 10.0)] {
            let got = r[0][k] * omega;
            assert!((got - want).abs() < 1e-11, "{got} instead of {want}");
        }
        assert_eq!((r[0][0], r[0][1]), (0.0, 180.0));
        assert_eq!(r[2][1], 182.0);
        let volume = 0.086 * 0.086 * 0.086 / 0.9;
        assert!((r[0][5] / volume - 1.0).abs() < 1e-12, "{}", r[0][5]);
        assert!((r[0][6] / 101_325.0 - 1.0).abs() < 1e-12, "{}", r[0][6]);
        let rho = 101_325.0 * 0.0289647 / (8.314462618 * 300.0);
        assert!((r[0][7] / (rho * volume) - 1.0).abs() < 1e-9, "{}", r[0][7]);
        assert_eq!(r[0][8], 1.0);
        for f in ["history.csv", "balance.csv"] {
            let h = columns(&dir.join(f), &["step", "crank_angle"]);
            assert_eq!(h.last().unwrap(), &[2.0, 182.0], "{f}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The closed cylinder over a revolution: the report finds the isentropic
    /// exponent of the gas, the trapped mass and next to no work; a run
    /// continued from a restart file goes on with the rows of `engine.csv`.
    #[test]
    fn a_closed_revolution_is_reported_on_the_isentrope() {
        let whole = scratch("whole");
        let keys = |end: f64| format!("end_angle = {end:?}\nstep_angle = 2.0\n{BOX}");
        ran(&piston(&keys(540.0), ""), &whole);
        let (r, files) = engine_report::run(&Options {
            run: whole.clone(),
            from_cycle: 1,
            fields: true,
            out: Some(whole.clone()),
        })
        .unwrap();
        assert_eq!(r.closed_periods.len(), 1);
        let c = &r.closed_periods[0];
        // γ = c_p/(c_p − R/M)
        let gamma = 1005.0 / (1005.0 - 8.314462618 / 0.0289647);
        for n in [c.compression_exponent, c.expansion_exponent] {
            let n = n.unwrap();
            assert!((n / gamma - 1.0).abs() < 1e-3, "{n} instead of {gamma}");
        }
        assert!(c.mass_change < 1e-13, "{}", c.mass_change);
        assert!((c.peak_angle - 360.0).abs() < 1e-9);
        // the work of the compression alone is p V (10^(γ−1) − 1)/(γ − 1)
        let pv = 101_325.0 * r.volume_max;
        let up = pv * (10f64.powf(gamma - 1.0) - 1.0) / (gamma - 1.0);
        let s = &r.cycles[0].strokes;
        assert_eq!(s.len(), 2);
        assert!((s[0].work / -up - 1.0).abs() < 2e-3, "{} J", s[0].work);
        assert!(r.cycles[0].work.abs() < 2e-3 * up, "{}", r.cycles[0].work);
        assert!(!r.cycles[0].complete && r.statistics.is_none());
        for f in ["engine_report.json", "engine_pv.svg", "engine_pressure.svg"] {
            assert!(files.contains(&whole.join(f)), "{f}: {files:?}");
        }
        // the first half, and the second from its restart file
        let parts = scratch("parts");
        let restart = "\n[run]\nrestart_every = 45\n";
        ran(&(piston(&keys(360.0), "") + restart), &parts);
        let t = piston(&keys(540.0), "")
            + &format!(
                "\n[run]\nrestart = '{}'\n",
                parts.join("restart.h5").display()
            );
        ran(&t, &parts);
        // (the last step of the first half ends on its end time, which is
        // the angle of the whole run to round-off only; the gas is at rest
        // in the last step, where that decides the number of outer
        // iterations and the pressure follows to their tolerance: 4e-11)
        let names = [
            "step",
            "crank_angle",
            "volume",
            "pressure",
            "mass",
            "temperature",
        ];
        let rows = |d: &Path| columns(&d.join("engine.csv"), &names);
        let (a, b) = (rows(&whole), rows(&parts));
        assert_eq!(a.len(), b.len(), "a continued run writes other rows");
        for (a, b) in a.iter().zip(&b) {
            for ((x, y), n) in a.iter().zip(b).zip(names) {
                assert!(
                    (x - y).abs() <= 1e-9 * x.abs(),
                    "{n}: {x} and continued {y}"
                );
            }
        }
        for d in [whole, parts] {
            let _ = std::fs::remove_dir_all(&d);
        }
    }

    /// The valve closes at 200 degrees while the piston still pushes gas out
    /// through the last gap, 4 kPa above the port. From then on the pressure
    /// of the cylinder is its p₀: nothing of the 4 kPa stays on top of it,
    /// and the pressure in the table is the isentrope of the closed gas.
    #[test]
    fn a_closing_valve_leaves_no_pressure_on_top() {
        use foehncraft_mesh::format::vtkhdf::read_cell_fields;
        let dir = scratch("closing");
        let t = text("engine_crank_cycles.toml")
            .replace("cycles = 2.0", "end_angle = 230.0")
            .replace("[90.0, 270.0, 360.0]", "[200.0, 230.0]");
        ran(&t, &dir);
        let r = columns(
            &dir.join("engine.csv"),
            &["crank_angle", "volume", "pressure", "closed"],
        );
        let at = |a: f64| r.iter().find(|r| r[0] == a).unwrap();
        assert!(at(200.0)[2] > 101_325.0 + 3e3, "{} Pa", at(200.0)[2]);
        assert_eq!((at(200.0)[3], at(201.0)[3]), (0.0, 1.0));
        let gamma = 1005.0 / (1005.0 - 8.314462618 / 0.0289647);
        let (a, b) = (at(201.0), at(230.0));
        let exact = a[2] * (a[1] / b[1]).powf(gamma);
        assert!((b[2] / exact - 1.0).abs() < 1e-3, "{} and {exact}", b[2]);
        // the pressure of the flow alone, as the field files have it
        let largest = |step: usize| {
            let f = dir.join(format!("fields_{step:06}.vtkhdf"));
            let v = read_cell_fields(&f, &["pressure"]).unwrap();
            v[0].iter().fold(0.0f64, |m, p| m.max(p.abs()))
        };
        assert!(largest(20) > 3e3, "{} Pa while open", largest(20));
        assert!(largest(50) < 50.0, "{} Pa while closed", largest(50));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The bundle and the case speak of the same cycle and region (ENG001),
    /// and a cylinder without a cell is refused.
    #[test]
    fn the_cylinder_fits_the_bundle() {
        let dir = scratch("refused");
        for keys in [
            "cycle = 360.0\ncycles = 1.0\nstep_angle = 1.0".to_string(),
            BOX.replace(" }", ", region = \"port\" }"),
            BOX.replace("[1.0, 0.0, 0.0]", "[-1.0, 0.0, 0.0]"),
        ] {
            let time = if keys.contains("cycles") {
                ""
            } else {
                "time_step = 2.5e-4\nend_time = 0.05\n"
            };
            let c = read(&piston(&keys, time)).unwrap();
            let Err(e) = run(&c, "engine", &dir, |_| {}) else {
                panic!("accepted: {keys}");
            };
            assert_eq!(diag::of_error(&e).code, "ENG001", "{keys}: {e:#}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The phase average of two field files with known values: the mean, the
    /// deviation and the energy of the change from cycle to cycle, exact.
    /// Files on different meshes are refused (ENG003).
    #[test]
    fn fields_of_the_same_angle_are_averaged() {
        use foehncraft_mesh::format::vtkhdf::read_cell_fields;
        use foehncraft_mesh::generate::BoxSpec;
        use foehncraft_mesh::vtkhdf::{CellField, write};
        let dir = scratch("phase");
        let mesh = |n: usize| {
            let s = serde_json::json!({"type": "hex", "cells": [n, 2, 2]});
            serde_json::from_value::<BoxSpec>(s)
                .unwrap()
                .generate()
                .unwrap()
        };
        let file = |n: usize, name: &str, u: f64| {
            let m = mesh(n);
            let f = |k: f64| {
                (0..m.n_cells)
                    .map(|c| k * (c + 1) as f64)
                    .collect::<Vec<_>>()
            };
            let (x, zero, p) = (f(u), f(0.0), f(100.0));
            let fields = [
                ("velocity_x", &x),
                ("velocity_y", &zero),
                ("velocity_z", &zero),
                ("pressure", &p),
            ]
            .map(|(name, values)| CellField { name, values });
            write(dir.join(name), &m, &fields).unwrap();
        };
        // 1200 rev/min from 180 degrees: 270 degrees is t = 12.5 ms, and the
        // next cycle 0.1 s later
        let series = |last: &str| {
            format!(
                "{{\"format\": \"foehncraft.series\", \"format_version\": 1, \"case\": \"made\", \"entries\": [\
                 {{\"step\": 90, \"time\": 0.0125, \"files\": {{\"fields\": \"a.vtkhdf\"}}}},\
                 {{\"step\": 810, \"time\": 0.1125, \"files\": {{\"fields\": \"{last}\"}}}}]}}"
            )
        };
        file(3, "a.vtkhdf", 1.0);
        file(3, "b.vtkhdf", 3.0);
        file(4, "c.vtkhdf", 3.0);
        let mut t = String::from(
            "# format = \"foehncraft-engine\"\n# case = \"made\"\n# engine_speed = 1200.0\n\
             # start_angle = 180.0\n# cycle_angle = 720.0\n\
             step,time,crank_angle,volume,pressure,mass,temperature,kinetic_energy,\
             turbulent_energy,swirl_ratio,tumble_ratio,cross_tumble_ratio,closed\n",
        );
        for i in 0..=16 {
            let a = 180.0 + 90.0 * f64::from(i);
            let v = 3.0 - 2.0 * f64::to_radians(a).cos();
            t += &format!(
                "{i},{:e},{a},{v},1e5,1,300,0,0,0,0,0,0\n",
                (a - 180.0) / 7200.0
            );
        }
        std::fs::write(dir.join("engine.csv"), t).unwrap();
        std::fs::write(dir.join("series.json"), series("b.vtkhdf")).unwrap();
        let o = Options {
            run: dir.clone(),
            from_cycle: 1,
            fields: true,
            out: Some(dir.join("report")),
        };
        let (r, _) = engine_report::run(&o).unwrap_or_else(|e| panic!("{e:#}"));
        assert_eq!(r.phase_means.len(), 1);
        let m = &r.phase_means[0];
        assert_eq!((m.angle, m.files.len()), (270.0, 2));
        // the change ±1 against the mean 2: a quarter of its energy
        assert!((m.cyclic_share - 0.25).abs() < 1e-12, "{}", m.cyclic_share);
        let v = read_cell_fields(
            &dir.join("report").join(&m.mean),
            &[
                "velocity_x",
                "velocity_x_rms",
                "pressure_rms",
                "cyclic_energy",
            ],
        )
        .unwrap();
        for c in 0..12 {
            let k = (c + 1) as f64;
            let want = [2.0 * k, k, 0.0, 0.5 * k * k];
            for (f, w) in v.iter().zip(want) {
                assert!((f[c] - w).abs() < 1e-12, "{} instead of {w}", f[c]);
            }
        }
        for bad in ["c.vtkhdf", "../c.vtkhdf"] {
            std::fs::write(dir.join("series.json"), series(bad)).unwrap();
            let e = engine_report::run(&o).expect_err(bad);
            assert_eq!(diag::of_error(&e).code, "ENG003", "{bad}: {e:#}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The estimate of the flat engine: the steps of two cycles over its two
    /// epochs, and the Mach number in the two gaps of the plate valve from
    /// the crank law; the low-Mach form is refused where it passes 1.
    #[test]
    fn the_estimate_knows_the_epochs_and_the_flow_through_the_valve() {
        let est = |sets: &[&str]| {
            let sets: Vec<String> = sets.iter().map(|s| (*s).into()).collect();
            let c = FlowCase::from_file_with(&cases().join("engine_crank_cycles.toml"), &sets)
                .unwrap_or_else(|e| panic!("{e:#}"));
            engine_estimate::estimate(&c, Path::new("none"), &BuildInfo::default())
                .unwrap_or_else(|e| panic!("{e:#}"))
        };
        let e = est(&[]);
        assert_eq!((e.from, e.to, e.cycles), (180.0, 1620.0, 2.0));
        assert_eq!(e.steps, 1440);
        // open from 540 to 920 degrees, closed from 200 to 540
        let steps: Vec<usize> = e.epochs.iter().map(|x| x.steps).collect();
        assert_eq!(steps, [760, 680]);
        assert_eq!(e.events, 4);
        assert!(e.epochs.iter().all(|x| x.cells == 774) && e.host_memory > 1e7);
        let f = e.valve_flow.as_ref().unwrap();
        // just before the valve closes at 200 degrees, with 0.5 mm lift: the
        // piston 86 mm wide, the gas through two gaps
        let speed = |theta: f64| {
            let (r, l) = (0.043, 0.148);
            let (s, c) = theta.to_radians().sin_cos();
            let w = 600.0 * std::f64::consts::PI / 30.0;
            w * r * s.abs() * (1.0 + r * c / (l * l - r * r * s * s).sqrt())
        };
        let gamma = 1005.0 / (1005.0 - 8.314462618 / 0.0289647);
        let sound = (gamma * 8.314462618 / 0.0289647 * 300.0f64).sqrt();
        assert!((f.speed_of_sound / sound - 1.0).abs() < 1e-9);
        // (at a whole degree next to the closing or the opening)
        let near = [199.0, 541.0, 540.0]
            .map(|a: f64| (a - f.peak_angle).rem_euclid(720.0).abs())
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        assert!(near < 1.01, "{}", f.peak_angle);
        let lift = f.peak_mach * sound;
        let gap = 0.086 * speed(f.peak_angle) / (2.0 * f.peak_speed);
        assert!((lift / f.peak_speed - 1.0).abs() < 1e-12);
        assert!((5e-4..6e-4).contains(&gap), "a gap of {gap} m");
        // twice the speed has twice the Mach number
        let fast = est(&["engine.speed=1200.0"]);
        let g = fast.valve_flow.as_ref().unwrap();
        assert!((g.peak_mach / f.peak_mach - 2.0).abs() < 1e-9);
        let six = est(&["engine.speed=6000.0"]);
        assert!(!six.passed());
        assert_eq!(six.diagnostics[0].code, "ENG002");
        assert!(est(&["engine.speed=100.0"]).diagnostics.is_empty());
    }
}
