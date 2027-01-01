//! The mould of a moulding cycle (step 41, stage P5, D562): `[mould]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_mould_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

/// `a` replaced by `b`; fails when the case does not hold `a`.
fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

fn code(text: &str) -> String {
    let e = match FlowCase::from_toml(text, &cases()) {
        Ok(c) => {
            let dir = out("refused");
            let e = run(&c, "refused", &dir, |_| {}).unwrap_err();
            let _ = std::fs::remove_dir_all(&dir);
            e
        }
        Err(e) => e,
    };
    diag::of_error(&e).code.to_string()
}

/// The column `column` of the table `file` of a run.
fn column(dir: &Path, file: &str, column: &str) -> Vec<f64> {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap_or_else(|| panic!("no column {column}"));
    lines
        .map(|row| row.split(',').nth(k).unwrap().parse().unwrap())
        .collect()
}

fn last(dir: &Path, name: &str) -> f64 {
    *column(dir, "mould.csv", name).last().unwrap()
}

/// The run of a case text; the folder is the caller's to remove.
fn ran(text: &str, name: &str) -> PathBuf {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    dir
}

/// A steady heat flow crosses the melt, the steel and the film of the
/// coolant in a row: the temperature of the mould and the heat flow are
/// those of the three resistances.
#[test]
fn a_steady_wall_stands_at_the_temperature_of_its_resistances() {
    let dir = ran(&text("mould_wall_steady.toml"), "steady");
    let (melt, steel, film) = (0.002 / 0.2, 0.010 / 30.0, 1.0 / 5000.0);
    let q = (503.15 - 323.15) / (melt + steel + film);
    // the first of ten layers: half a layer behind the wall
    let surface = 323.15 + q * (film + steel - 0.0005 / 30.0);
    let flow = q * 0.005 * 0.001;
    let t = last(&dir, "ymin_surface_T");
    assert!((t - surface).abs() < 1e-6, "{t} vs {surface}");
    for name in ["ymin_heat", "ymin_coolant_heat"] {
        let h = last(&dir, name);
        assert!((h / flow - 1.0).abs() < 1e-8, "{name}: {h} vs {flow}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// What a closed part loses is what its mould takes, and what the mould
/// takes it holds or has passed on to the coolant, in every row.
#[test]
fn a_closed_mould_keeps_the_books_of_its_heat() {
    let t = with(
        &text("mould_cooled_box.toml"),
        "steps = 1500",
        "steps = 300",
    );
    let dir = ran(&t, "box");
    let col = |name: &str| column(&dir, "mould.csv", name);
    let (part, mould, coolant, stored) = (
        col("part_heat"),
        col("mould_heat"),
        col("coolant_heat"),
        col("mould_stored"),
    );
    // 5 mm by 2 mm by 1 mm of melt, 180 K above the coolant
    let all = 1000.0 * 2000.0 * 1.0e-8 * 180.0;
    for i in 0..part.len() {
        assert!(
            (part[i] + mould[i] - all).abs() < 1e-9 * all,
            "row {i}: {} + {}",
            part[i],
            mould[i]
        );
        assert!(
            (mould[i] - coolant[i] - stored[i]).abs() < 1e-9 * all,
            "row {i}"
        );
    }
    let n = part.len() - 1;
    assert!(mould[n] > 0.5 * all && coolant[n] > 0.0 && stored[n] > coolant[n]);
    assert_eq!(col("gate_heat")[n], 0.0);
    // the walls of the mould in the file for the next cycle
    assert!(dir.join("mould_walls.csv").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A filling keeps the books of its heat (D579): what comes in through the
/// gate is in the part or went to the mould, but for the heat of the air
/// (2 parts in 1000 at most), while the melt runs through a cold slit; and
/// the heat balance of the energy equation closes to round-off, with the
/// heat that the crystals set free and that of the volume given up as rows.
#[test]
fn a_filling_keeps_the_books_of_its_heat() {
    let t = with(
        &text("mould_cycle_slit.toml"),
        "end_time = 12.0",
        "end_time = 0.03",
    );
    let dir = ran(&t, "filling");
    let col = |name: &str| column(&dir, "mould.csv", name);
    let (gate, part, mould, shrunk) = (
        col("gate_heat"),
        col("part_heat"),
        col("mould_heat"),
        col("shrinkage_heat"),
    );
    let held = |i: usize| part[i] + mould[i] + shrunk[i] - gate[i];
    let n = gate.len() - 1;
    // the slit is full and most of the heat came in by the gate
    assert!(last(&dir, "part_volume") > 7.9e-8, "a short shot");
    assert!(gate[n] > 4.0 * part[0]);
    for i in 0..=n {
        assert!(
            (held(i) - held(0)).abs() < 2e-3 * gate[n],
            "row {i}: {} J missing of {} J",
            held(0) - held(i),
            gate[n]
        );
    }
    let off = column(&dir, "heat.csv", "relative");
    assert!(off.iter().all(|x| *x < 1e-8), "{off:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The next cycle starts with the steel of the one before, and a pause
/// with the mould open cools the steel towards the coolant alone.
#[test]
fn the_next_cycle_starts_with_the_mould_of_the_last() {
    let t = with(
        &text("mould_cooled_box.toml"),
        "steps = 1500",
        "steps = 100",
    );
    let first = ran(&t, "first");
    let held = last(&first, "mould_stored");
    let folder = first.display().to_string().replace('\\', "/");
    let next = with(
        &t,
        "layers = 10\n",
        &format!("layers = 10\nstart_from = \"{folder}\"\n"),
    );
    let second = ran(&next, "second");
    let stored = column(&second, "mould.csv", "mould_stored");
    let mould = column(&second, "mould.csv", "mould_heat");
    let coolant = column(&second, "mould.csv", "coolant_heat");
    // the first row: the heat of the first run plus one step
    assert!((stored[0] - held - mould[0] + coolant[0]).abs() < 1e-9 * held);
    assert!(stored[0] > held);
    // a pause: no heat from the cavity, the steel loses to the coolant
    let paused = with(&next, "layers = 10\n", "layers = 10\nopen_time = 5.0\n");
    let third = ran(&paused, "third");
    let (s, m, c) = (
        column(&third, "mould.csv", "mould_stored")[0],
        column(&third, "mould.csv", "mould_heat")[0],
        column(&third, "mould.csv", "coolant_heat")[0],
    );
    assert!((s - held - m + c).abs() < 1e-9 * held, "{s} {held} {m} {c}");
    assert!(c > 0.1 * held && s < stored[0]);
    // a file that does not fit is refused
    let other = with(&next, "layers = 10\n", "layers = 6\n");
    assert_eq!(code(&other), "MLD003");
    for d in [first, second, third] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

#[test]
fn a_mould_refuses_what_it_cannot_do() {
    let t = text("mould_cooled_box.toml");
    for (a, b, c) in [
        ("thickness = 0.010", "thickness = 0.0", "MLD001"),
        ("layers = 10", "layers = 0", "MLD001"),
        (
            "walls = [\"ymin\", \"ymax\"]",
            "walls = [\"ymin\", \"zmin\"]",
            "MLD001",
        ),
        (
            "walls = [\"ymin\", \"ymax\"]",
            "walls = [\"ymin\", \"ymin\"]",
            "MLD001",
        ),
        ("layers = 10", "layers = 10\nopen_time = 2.0", "MLD001"),
        (
            "[boundary.ymax]\ntype = \"wall\"\n",
            "[boundary.ymax]\ntype = \"wall\"\n[boundary.ymax.energy]\ntemperature = 300.0\n",
            "MLD001",
        ),
        ("[time]", "[run]\nrestart = \"nowhere\"\n\n[time]", "MLD002"),
    ] {
        assert_eq!(code(&with(&t, a, b)), c, "{b}");
    }
}

/// 1 cm of syrup sinks through a film of air half a cell thick onto a plate
/// that vents. The load of the plate does not swing from step to step while
/// the air leaves (an open vent follows the pressure of the same step), and
/// it is the weight of the syrup afterwards. In between it stays up to a
/// third below the weight: the cell that holds the film is the only one
/// across it. Without the normal part of the transposed stress in the force
/// it was 0.41 of the weight at 8 ms.
#[test]
fn a_plate_that_vents_carries_the_weight() {
    let dir = ran(SYRUP_ON_AIR, "syrup_on_air");
    let t = column(&dir, "monitors.csv", "time");
    let weight = 1400.0 * 9.81 * 0.0105 * 0.004 * 0.001;
    let load: Vec<f64> = (column(&dir, "monitors.csv", "load.y").iter())
        .map(|f| -f / weight)
        .collect();
    assert!(t.len() > 290);
    for (t, r) in t.iter().zip(&load) {
        if (0.004..0.03).contains(t) {
            assert!((0.6..1.05).contains(r), "load over weight {r} at {t} s");
        }
        if *t > 0.05 {
            assert!((r - 1.0).abs() < 0.02, "load over weight {r} at {t} s");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

const SYRUP_ON_AIR: &str = r#"
case_format = "0.8"
[mesh.generate]
type = "hex"
dimension = 2
lower = [0.0, 0.0, 0.0]
upper = [0.004, 0.02, 0.001]
cells = [4, 20, 1]
[fluid]
density = 1.2
viscosity = 1.8e-5
operating_pressure = 101325.0
[gravity]
vector = [0.0, -9.81, 0.0]
[vof]
full_stress = true
[[vof.phase]]
name = "syrup"
density = 1400.0
[vof.phase.rheology]
model = "power_law"
consistency = 5.0
index = 1.0
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[vof.venting]
walls = ["ymin"]
pressure_scale = 68.7
open = true
[[vof.region]]
shape = "box"
lower = [0.0, 0.0, 0.0]
upper = [0.004, 0.001, 0.001]
alpha = 0.5
[[vof.region]]
shape = "box"
lower = [0.0, 0.001, 0.0]
upper = [0.004, 0.011, 0.001]
[boundary]
xmin = { type = "slip-wall" }
xmax = { type = "slip-wall" }
ymin = { type = "wall" }
ymax = { type = "static-pressure-outlet", pressure = 101325.0 }
zmin = { type = "symmetry" }
zmax = { type = "symmetry" }
[solver]
algorithm = "piso"
outer_iterations = 4
[time]
scheme = "bdf1"
time_step = 2e-4
steps = 300
[[monitor]]
name = "load"
quantity = "force"
boundaries = ["ymin"]
[monitors]
every = 1
[verification]
require_convergence = false
"#;
