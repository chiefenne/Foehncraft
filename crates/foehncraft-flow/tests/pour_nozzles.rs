//! Nozzles inside the mesh (step 42, PO5, `[[vof.nozzle]]`).

use foehncraft_flow::case::{FlowCase, run};
use std::path::{Path, PathBuf};

const SCALE: f64 = 0.001;
/// Most liquid in the wall of a tube, over that in the tube.
const SOAKED: f64 = 0.05;

/// Syrup from a slot of 5 mm, 1 mm deep, in a box of cells of 1 mm that is
/// open above.
fn pour(nozzle: &str, steps: usize) -> String {
    format!(
        r#"
case_format = "0.8"
[mesh.generate]
type = "hex"
dimension = 2
lower = [-0.02, 0.0, 0.0]
upper = [0.02, 0.03, 0.001]
cells = [40, 30, 1]
[fluid]
density = 1.2
viscosity = 1.8e-5
operating_pressure = 101325.0
[gravity]
vector = [0.0, -9.81, 0.0]
[vof]
[[vof.phase]]
name = "syrup"
density = 1400.0
viscosity = 5.0
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[[vof.nozzle]]
name = "slot"
diameter = 0.005
flow = [[0.0, 0.0], [0.01, 2.1]]
{nozzle}
[boundary.xmin]
type = "slip-wall"
[boundary.xmax]
type = "slip-wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
algorithm = "piso"
log_every = 1000
[solver.pressure]
tolerance = 1e-10
[time]
scheme = "bdf1"
time_step = 2e-4
steps = {steps}
[output]
vtkhdf = false
fields_every = 0
[verification]
require_convergence = false
"#
    )
}

fn folder(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_pour_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn go(text: &str, out: &Path) -> anyhow::Result<()> {
    let case = FlowCase::from_toml(text, out)?;
    run(&case, "pour", out, |_| ())?;
    Ok(())
}

/// The columns of `vof.csv` of a run, by name.
fn table(out: &Path, names: &[&str]) -> Vec<Vec<f64>> {
    let text = std::fs::read_to_string(out.join("vof.csv")).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let at: Vec<usize> = (names.iter())
        .map(|n| (head.iter().position(|h| h == n)).unwrap_or_else(|| panic!("no {n} in {head:?}")))
        .collect();
    lines
        .map(|l| {
            let v: Vec<&str> = l.split(',').collect();
            at.iter().map(|k| v[*k].parse().unwrap()).collect()
        })
        .collect()
}

/// The liquid in the mesh grows by what the nozzle pours, and that is the
/// integral of the flow of the case: at rest, tilted, and on a path.
#[test]
fn the_liquid_grows_by_what_is_poured() {
    let cases = [
        ("rest", "position = [0.0, 0.015, 0.0]"),
        (
            "tilted",
            "position = [-0.005, 0.015, 0.0]\ndirection = [0.5, -1.0, 0.0]",
        ),
        (
            "moving",
            "path = [[0.0, -0.008, 0.015, 0.0], [0.05, 0.007, 0.015, 0.0]]",
        ),
    ];
    for (name, nozzle) in cases {
        let out = folder(name);
        go(&pour(nozzle, 200), &out).unwrap();
        let t = table(
            &out,
            &["time", "volume", "poured", "in_nozzles", "in_walls"],
        );
        let (a, b) = (&t[0], t.last().unwrap());
        // kg/s per metre: a rise over 0.01 s, then 2.1; 1 mm deep
        let of_case = |t: f64| 2.1 * (t - 0.005) / 1400.0 * SCALE;
        let (grown, poured) = (b[1] - a[1], b[2] - a[2]);
        eprintln!(
            "{name}: grown {grown:.5e}, poured {poured:.5e}, case {:.5e} m3",
            of_case(b[0])
        );
        assert!(
            (grown / poured - 1.0).abs() < 1e-3,
            "{name}: {grown} {poured}"
        );
        assert!((b[2] / of_case(b[0]) - 1.0).abs() < 0.02, "{name}");
        // a tube that moves leaves liquid in the cells of its wall, and
        // gets it back
        let soaked = b[4] / b[3];
        eprintln!("{name}: {:.2} % of the tube in its wall", 100.0 * soaked);
        assert!(soaked < SOAKED, "{name}: {soaked}");
    }
}

/// A nozzle that is shut keeps its liquid over 60 long steps (0.3 s): the
/// force that holds it bears its weight. Without that, 11 % had sunk out.
#[test]
fn a_shut_nozzle_keeps_its_liquid() {
    let out = folder("shut");
    let text = pour("position = [0.0, 0.015, 0.0]", 60)
        .replace("[0.01, 2.1]", "[0.01, 0.0]")
        .replace("time_step = 2e-4", "time_step = 5e-3");
    go(&text, &out).unwrap();
    let rows = table(&out, &["in_nozzles"]);
    let (first, last) = (rows[0][0], rows[rows.len() - 1][0]);
    assert!((last / first - 1.0).abs() < 0.001, "{first} {last}");
    let _ = std::fs::remove_dir_all(&out);
}

/// A run stopped at half of its steps and continued is the whole run.
#[cfg(feature = "hdf5")]
#[test]
fn a_moving_nozzle_continues_bitwise() {
    let text = pour(
        "path = [[0.0, -0.008, 0.015, 0.0], [0.05, 0.007, 0.015, 0.0]]",
        20,
    );
    let dir = folder("restart");
    let part = |name: &str, steps: usize, from: Option<PathBuf>| {
        let mut c = FlowCase::from_toml(&text, &dir).unwrap();
        c.time.as_mut().unwrap().steps = Some(steps);
        c.run.restart = from;
        let out = dir.join(name);
        run(&c, name, &out, |_| ()).unwrap();
        let file = out.join("restart.h5");
        (foehncraft_flow::restart::read(&file).unwrap(), file)
    };
    let (whole, _) = part("whole", 20, None);
    let (_, half) = part("half", 10, None);
    let (two, _) = part("two", 20, Some(half));
    assert!(whole.vof.is_some());
    assert_eq!(whole.vof, two.vof);
    assert_eq!(whole.state.p, two.state.p);
    assert_eq!(whole.state.u.x, two.state.u.x);
    assert_eq!(whole.state.mass_flux, two.state.mass_flux);
}

/// What the nozzles do not go with ends in VOF001 with the reason.
#[test]
fn what_does_not_go_together_is_refused() {
    let ok = pour("position = [0.0, 0.015, 0.0]", 1);
    let twice = format!(
        "{ok}\n[[vof.nozzle]]\nname = \"slot\"\ndiameter = 0.005\nflow = 1.0\nposition = [0.0, 0.02, 0.0]\n"
    );
    let gas_first = ok.replace(
        "name = \"syrup\"\ndensity = 1400.0",
        "name = \"syrup\"\ndensity = 0.5",
    );
    let shut = ok.replace(
        "type = \"static-pressure-outlet\"\npressure = 101325.0",
        "type = \"wall\"",
    );
    let thin = ok.replace("diameter = 0.005", "diameter = 0.003");
    let high = ok.replace(
        "position = [0.0, 0.015, 0.0]",
        "position = [0.0, 0.028, 0.0]",
    );
    for (name, text, says) in [
        ("twice", &twice, "two nozzles"),
        ("gas_first", &gas_first, "liquid first"),
        ("shut", &shut, "pressure outlet"),
        ("thin", &thin, "4 cells across"),
        ("high", &high, "not in the mesh"),
    ] {
        let e = go(text, &folder(name)).unwrap_err();
        assert_eq!(foehncraft_flow::diag::of_error(&e).code, "VOF001", "{name}");
        let e = format!("{e:#}");
        assert!(e.contains(says), "{name}: {e}");
    }
}
