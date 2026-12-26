//! Castings, stage M1 of step 41: the freezing paths of alloys, the gap
//! between casting and mould, the solidification times and the criterion of
//! Niyama, docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_casting_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

/// Runs `text` into the folder of `name` and keeps the folder.
fn run_text(text: &str, name: &str) -> (FlowReport, PathBuf) {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    (run(&case, name, &dir, |_| {}).unwrap(), dir)
}

fn l2(r: &FlowReport) -> f64 {
    let s = &r.solves.last().unwrap().scalars;
    s.iter()
        .find(|s| s.name == "temperature")
        .unwrap()
        .l2
        .unwrap()
}

fn closes(r: &FlowReport, bound: f64) {
    let h = r.solves[0].transient.as_ref().unwrap();
    assert!(h.heat_relative_max.unwrap() < bound, "{h:?}");
}

/// The last row of a csv file by its columns.
fn last(dir: &Path, file: &str, column: &str) -> f64 {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut rows = t.lines().filter(|l| !l.starts_with('#'));
    let at = rows
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap();
    let row = rows.next_back().unwrap();
    row.split(',').nth(at).unwrap().parse().unwrap()
}

/// The exact front case with 200 cells and steps of 0.05 s.
fn front() -> String {
    let t = with(
        &text("casting_eutectic_front.toml"),
        "[400, 1, 1]",
        "[200, 1, 1]",
    );
    with(&t, "time_step = 0.025", "time_step = 0.05")
}

/// The metal of the front case in one layer of cells of 1 mm that loses 1 MW/m²: the
/// melting table is `table`, the temperature after `time` s is `t`.
fn one_cell(table: &str, time: f64, t: f64) -> String {
    let c = front();
    let c = with(&c, "[200, 1, 1]", "[1, 2, 1]");
    let c = with(&c, "upper = [0.2, ", "upper = [0.001, ");
    let c = with(&c, "end_time = 10.0", &format!("end_time = {time:?}"));
    let c = with(&c, "time_step = 0.05", "time_step = 0.01");
    let c = with(&c, "temperature = \"Tw\"", "heat_flux = -1.0e6");
    let c = with(&c, "scalar_max_error = 0.5", "scalar_max_error = 1e-3");
    let at = c.find("\npath = ").unwrap() + 1;
    let end = at + c[at..].find("latent_heat").unwrap();
    let c = format!("{}{table}\n{}", &c[..at], &c[end..]);
    let at = c.find("exact = ").unwrap();
    let end = at + c[at..].find('\n').unwrap();
    let c = format!("{}exact = {t:?}{}", &c[..at], &c[end..]);
    let at = c.find("lines = [").unwrap();
    c[..at].to_string()
}

/// A drop of melt that loses heat at a constant rate follows its enthalpy:
/// ρ V (c (T₀ − T) + L (1 − f(T))) = q t, with f(T) of the lever rule, of
/// Scheil and of a table, down to the eutectic, on it, and below it.
#[test]
fn a_cell_follows_the_freezing_path() {
    let (t0, te, tl, tm, k) = (973.15, 821.4, 919.0, 933.5, 0.17_f64);
    let scheil = |t: f64| ((tm - t) / (tm - tl)).powf(-1.0 / (1.0 - k));
    let lever = |t: f64| 1.0 - (tl - t) / ((1.0 - k) * (tm - t));
    // the time (s) at which 1 mm at 1 MW/m² is at t with the fraction f
    let when = |t: f64, f: f64| 2550.0 * 1e-3 * (1050.0 * (t0 - t) + 3.9e5 * (1.0 - f)) / 1e6;
    let binary = "solvent_temperature = 933.5\npartition = 0.17";
    // the lever rule has no eutectic here: the last melt is gone at
    // 933.5 − 14.5/0.17 = 848.2 K
    for (name, table, t, f) in [
        (
            "scheil_mush",
            format!("path = \"scheil\"\n{binary}"),
            890.0,
            scheil(890.0),
        ),
        (
            "scheil_eutectic",
            format!("path = \"scheil\"\n{binary}"),
            te,
            0.5 * scheil(te),
        ),
        (
            "scheil_solid",
            format!("path = \"scheil\"\n{binary}"),
            800.0,
            0.0,
        ),
        (
            "lever_mush",
            format!("path = \"lever\"\n{binary}"),
            870.0,
            lever(870.0),
        ),
        (
            "lever_solid",
            format!("path = \"lever\"\n{binary}"),
            835.0,
            0.0,
        ),
        (
            "table_mush",
            "path = \"table\"\ntable = [[821.4, 0.05], [900.0, 0.4], [919.0, 1.0]]".to_string(),
            905.0,
            0.4 + 0.6 * 5.0 / 19.0,
        ),
    ] {
        // whole steps of 10 ms: move the time to the next and take T there
        let time = (when(t, f) / 0.01).round() * 0.01;
        let lost = time * 1e6 / 2.55 - 3.9e5;
        let at = match name {
            "scheil_eutectic" => te,
            "scheil_solid" | "lever_solid" => t0 - lost / 1050.0,
            _ => {
                let path = |t: f64| match name {
                    "scheil_mush" => scheil(t),
                    "lever_mush" => lever(t),
                    _ => 0.4 + 0.6 * (t - 900.0) / 19.0,
                };
                let (mut lo, mut hi) = (te, tl);
                for _ in 0..100 {
                    let m = 0.5 * (lo + hi);
                    if when(m, path(m)) > time {
                        lo = m
                    } else {
                        hi = m
                    }
                }
                0.5 * (lo + hi)
            }
        };
        let (r, dir) = run_text(&one_cell(&table, time, at), name);
        closes(&r, 1e-7);
        assert!(l2(&r) < 1e-4, "{name}: {} K off {at} K", l2(&r));
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The two fronts of an alloy that freezes from a wall, with a tenth of the
/// melt left for the eutectic: Tien & Geiger's similarity solution, and the
/// fields of the casting against what follows from it.
#[test]
fn an_alloy_freezes_with_two_fronts() {
    let (mut e, mut off) = (Vec::new(), Vec::new());
    for (n, dt) in [(100, 0.1), (400, 0.025), (1600, 0.00625)] {
        let t = with(&front(), "[200, 1, 1]", &format!("[{n}, 1, 1]"));
        let t = with(&t, "time_step = 0.05", &format!("time_step = {dt}"));
        let t = with(&t, "scalar_max_error = 0.5", "scalar_max_error = 5.0");
        // (the records are read from the restart file, which is HDF5)
        let kept = cfg!(feature = "hdf5");
        let t = format!("{t}\n[run]\nrestart_final = {kept}\n");
        let (r, dir) = run_text(&t, &format!("front{n}"));
        closes(&r, 1e-7);
        e.push(l2(&r));
        if kept {
            off.push(records(&dir, 0.2 / f64::from(n)));
        }
        // one pool: the melt ahead of the front
        assert_eq!(last(&dir, "casting.csv", "fluid_pools"), 1.0);
        let _ = std::fs::remove_dir_all(&dir);
    }
    println!("front: errors {e:?} K; local time and Niyama off by {off:?}");
    assert!(e[2] < 0.5 && e[2] < 0.5 * e[0], "{e:?}");
    assert!(
        off.last().is_none_or(|x| x.iter().all(|x| *x < 0.05)),
        "{off:?}"
    );
}

/// How far the local solidification time and the number of Niyama of the
/// cells between 5 and 15 mm are off the exact ones, (x/2)² (1/a² − 1/b²)
/// and √(2 T' t/x) at T* = T_e + 0.1 (T_l − T_e), the same at every x.
fn records(dir: &Path, h: f64) -> [f64; 2] {
    let (a, b) = (0.002_700_417_760_797_019, 0.005_169_590_493_514_5_f64);
    let am: f64 = 150.0 / (2550.0 * (1050.0 + 3.9e5 * 0.9 / 97.6));
    let w = am.sqrt();
    let (ea, eb) = (erf(a / w), erf(b / w));
    // T* at z = x/(2 √(a_m t)): T' = 97.6 · 2/√π e^(−z²)/(2 √(a_m t) (eb − ea))
    let (mut lo, mut hi) = (a / w, b / w);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if erf(m) < ea + 0.1 * (eb - ea) {
            lo = m
        } else {
            hi = m
        }
    }
    let z = 0.5 * (lo + hi);
    let slope = 97.6 * 2.0 / std::f64::consts::PI.sqrt() * (-z * z).exp() / (eb - ea);
    let niyama = (2.0 * slope / (z * 4.0 * am)).sqrt();
    let r = foehncraft_flow::restart::read(&dir.join("restart.h5")).unwrap();
    let of = |n: &str| {
        let s = r.state.scalars.iter().find(|s| s.name == n);
        s.unwrap().phi.clone()
    };
    let k = [of("local_solidification_time"), of("niyama")];
    let mut off = [0.0_f64; 2];
    for c in 0..k[0].len() {
        let x = (c as f64 + 0.5) * h;
        if x > 0.005 && x < 0.015 {
            // (the last melt of a cell freezes at its far face)
            let far = x + 0.5 * h;
            let local = 0.25 * ((far / a).powi(2) - (x / b).powi(2));
            off[0] = off[0].max((k[0][c] / local - 1.0).abs());
            off[1] = off[1].max((k[1][c] / niyama - 1.0).abs());
        }
    }
    off
}

/// erf by its series (Abramowitz & Stegun 7.1.6).
fn erf(x: f64) -> f64 {
    let (mut s, mut t) = (x, x);
    for n in 1..200 {
        t *= 2.0 * x * x / (2.0 * f64::from(n) + 1.0);
        s += t;
    }
    2.0 / std::f64::consts::PI.sqrt() * (-x * x).exp() * s
}

/// A block that has set shrinks away from its mould: metal and mould of one
/// cell each, both without a gradient, the mould at 500 K. With R = 1/h + B (T_s − T), B = β L/k_gas:
/// t = ρ c d ((1/h + B (T_s − T_m)) ln(θ₀/θ) − B (θ₀ − θ)), θ = T − T_m.
#[test]
fn the_gap_of_a_casting_opens() {
    let (h, b) = (1000.0, 2.4e-5 * 0.05 / 0.05);
    let (ts, tm, t0) = (821.4, 500.0, 821.0);
    let when = |t: f64| {
        let (a, z) = (t0 - tm, t - tm);
        2550.0 * 1050.0 * 0.01 * ((1.0 / h + b * (ts - tm)) * (a / z).ln() - b * (a - z))
    };
    let (mut lo, mut hi) = (tm + 1.0, t0);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if when(m) > 40.0 { lo = m } else { hi = m }
    }
    let end = 0.5 * (lo + hi);
    let c = front();
    let c = with(
        &c,
        "[200, 1, 1]",
        "[2, 2, 1]\nzones = [{ name = \"mould\", lower = [0.01, 0.0, 0.0], upper = [0.02, 0.001, 0.001] }]",
    );
    let c = with(&c, "upper = [0.2, ", "upper = [0.02, ");
    let c = with(&c, "conductivity = 150.0", "conductivity = 1.0e6");
    let c = with(&c, "temperature = \"Tw\"", "heat_flux = -0.0");
    let c = with(&c, "heat_flux = 0.0", "temperature = 500.0");
    let c = with(&c, "end_time = 10.0", "end_time = 40.0");
    let c = with(&c, "time_step = 0.05", "time_step = 0.1");
    let c = with(&c, "T0 = 973.15", "T0 = 821.0");
    let c = with(&c, "[energy.melting.casting]\n", "");
    let at = c.find("exact = ").unwrap();
    let stop = at + c[at..].find('\n').unwrap();
    let c = format!(
        "{}exact = \"if(x < 0.01, {end:?}, 500.0)\"{}",
        &c[..at],
        &c[stop..]
    );
    let at = c.find("lines = [").unwrap();
    let c = format!(
        "{}\n[materials.block]\nkind = \"solid\"\ndensity = 1000.0\nspecific_heat = 1000.0\n\
         conductivity = 1.0e6\n[regions.mould]\nkind = \"solid\"\nzones = [\"mould\"]\n\
         material = \"block\"\n[regions.mould.initial]\ntemperature = 500.0\n\
         [interfaces.gap]\nregions = [\"fluid\", \"mould\"]\ncasting_gap = {{ liquid = 5000.0, \
         solid = 1000.0, shrinkage_length = 0.05, expansion = 2.4e-5, gas_conductivity = 0.05 }}\n",
        &c[..at]
    );
    let (r, dir) = run_text(&c, "gap");
    // (round-off of the two cells joined by 1e6 W/(m K))
    closes(&r, 1e-6);
    let _ = std::fs::remove_dir_all(&dir);
    println!("gap: {} K off {end} K", l2(&r));
    assert!(l2(&r) < 0.02, "{} K off {end} K", l2(&r));
}

/// A run that is continued from its restart file keeps the records.
#[cfg(feature = "hdf5")]
#[test]
fn a_restart_keeps_the_solidification_times() {
    let t = with(&front(), "end_time = 10.0", "end_time = 2.0");
    let t = with(&t, "time_step = 0.05", "time_step = 0.0625");
    // (one key of the structure of the metal brings all its records)
    let t = with(
        &t,
        "[energy.melting.casting]",
        "[energy.melting.casting]\nhot_tear_index = true",
    );
    let mut whole = FlowCase::from_toml(&t, &cases()).unwrap();
    whole.run.restart_final = true;
    let (a, b, c) = (out("whole"), out("half"), out("rest"));
    run(&whole, "casting", &a, |_| {}).unwrap();
    let mut first = whole.clone();
    first.time.as_mut().unwrap().end_time = Some(1.0);
    run(&first, "casting", &b, |_| {}).unwrap();
    let mut rest = whole.clone();
    rest.run.restart = Some(b.join("restart.h5"));
    run(&rest, "casting", &c, |_| {}).unwrap();
    let of = |d: &Path| {
        let r = foehncraft_flow::restart::read(&d.join("restart.h5")).unwrap();
        foehncraft_flow::casting::FIELDS.map(|n| {
            let s = r.state.scalars.iter().find(|s| s.name == n).unwrap();
            (s.phi.clone(), s.old.clone())
        })
    };
    let (x, y) = (of(&a), of(&c));
    // (the arms and the grains have no key here)
    for (n, v) in foehncraft_flow::casting::FIELDS.iter().zip(&x).take(4) {
        assert!(v.0.iter().any(|v| *v > 0.0), "no {n}");
    }
    assert_eq!(x, y, "the records differ");
    for d in [a, b, c] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// What does not fit is refused.
#[test]
fn casting_refuses_what_it_does_not_have() {
    let code = |t: &str| {
        let e = match FlowCase::from_toml(t, &cases()) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &out("refused"), |_| {}).err().unwrap(),
        };
        diag::of_error(&e).code.to_string()
    };
    let base = front();
    let points = "table = [[821.4, 0.1], [919.0, 1.0]]";
    for (a, b, want) in [
        (points, "table = [[821.4, 0.1], [919.0, 0.9]]", "MEL001"),
        (points, "table = [[830.0, 0.1], [919.0, 1.0]]", "MEL001"),
        (points, "", "MEL001"),
        (points, "partition = 0.17", "MEL001"),
        ("path = \"table\"", "path = \"scheil\"", "MEL001"),
        ("path = \"table\"\n", "", "MEL001"),
        (
            "[energy.melting.casting]",
            "[energy.melting.casting]\nniyama_at = 0.6",
            "MEL001",
        ),
        // (the path of a table gives no growth restriction)
        (
            "[energy.melting.casting]",
            "[energy.melting.casting]\ngrain_size = { smallest = 1e-4, growth = 5e-3 }",
            "MEL001",
        ),
        (
            "[energy.melting.casting]",
            "[energy.melting.casting]\ndendrite_arm_spacing = { coefficient = 0.0 }",
            "MEL001",
        ),
    ] {
        assert_eq!(code(&with(&base, a, b)), want, "{a} -> {b}");
    }
    let mould = text("casting_boss_mould.toml");
    for (a, b) in [
        (
            "casting_gap = {",
            "contact_resistance = 1e-4\ncasting_gap = {",
        ),
        ("liquid = 2500.0", "liquid = 0.0"),
        (", gas_conductivity = 0.05", ""),
        (
            "regions = [\"fluid\", \"mould\"]",
            "regions = [\"sleeve\", \"mould\"]",
        ),
    ] {
        assert_eq!(code(&with(&mould, a, b)), "CHT004", "{a} -> {b}");
    }
}

/// The index of Clyne and Davies, the arms and the grains of one cell of
/// aluminium with copper that loses heat at a constant rate, in closed form:
/// the time goes with the enthalpy. The index has its peak at a low copper
/// content, where the last melt freezes over a long range and no eutectic is
/// left to fill the gaps.
#[cfg(feature = "hdf5")]
#[test]
fn a_cell_keeps_the_structure_of_its_cooling() {
    let (te, tm, k, t0, c, latent) = (821.4, 933.5, 0.17_f64, 973.15, 1050.0, 3.9e5);
    // 1 mm of 2550 kg/m³ at 1 MW/m²
    let seconds = |h: f64| 2550.0 * 1e-3 * h / 1e6;
    let mut found = Vec::new();
    for copper in [0.3, 0.9, 1.8, 4.5] {
        // 3.4 K for 1 % of copper
        let tl = tm - 3.4 * copper;
        let at = |f: f64| (tm - (tm - tl) * f.powf(-(1.0 - k))).max(te);
        let when = |f: f64| seconds(c * (t0 - at(f)) + latent * (1.0 - f));
        let want = (when(0.01) - when(0.1)) / (when(0.1) - when(0.6));
        let end = (when(1e-9) / 0.01).ceil() * 0.01 + 0.5;
        let table = format!("path = \"scheil\"\nsolvent_temperature = {tm:?}\npartition = {k:?}");
        let t = with(&one_cell(&table, end, 0.0), "scalar_max_error = 1e-3", "#");
        let t = with(&t, "liquidus = 919.0", &format!("liquidus = {tl:?}"));
        let t = with(&t, "exact = 0.0\n", "");
        let t = with(
            &t,
            "[energy.melting.casting]",
            "[energy.melting.casting]\nhot_tear_index = true\n\
             dendrite_arm_spacing = { coefficient = 7.5e-6, exponent = 0.39 }\n\
             grain_size = { smallest = 1.0e-4, growth = 5.0e-3 }",
        );
        let dir = out(&format!("structure_{copper}"));
        let mut case = FlowCase::from_toml(&t, &cases()).unwrap();
        case.run.restart_final = true;
        run(&case, "structure", &dir, |_| {}).unwrap();
        let r = foehncraft_flow::restart::read(&dir.join("restart.h5")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        let field = |n: &str| r.state.scalars.iter().find(|s| s.name == n).unwrap().phi[0];
        let index = field("hot_tear_index");
        println!("{copper} % Cu: index {index}, closed form {want}");
        assert!((index / want - 1.0).abs() < 0.02, "{index} for {want}");
        let took = when(1e-9) - when(1.0);
        let arms = 7.5e-6 * took.powf(0.39);
        assert!((field("dendrite_arm_spacing") / arms - 1.0).abs() < 0.01);
        let q = (tm - tl) * (1.0 - k);
        let grains = 1.0e-4 + 5.0e-3 / (q * (1e6 / (2550.0 * 1e-3 * c)).sqrt());
        let size = field("grain_size");
        assert!((size / grains - 1.0).abs() < 1e-6, "{size} for {grains}");
        found.push(index);
    }
    assert!(found[1] > found[3] && found[2] > found[3], "{found:?}");
}
