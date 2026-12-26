//! Liquid as particles in a flow (step 40, stage S5): the wave of two
//! fluids, a drop through a zone, and what `[sph]` refuses.

use foehncraft_flow::case::{FlowCase, run};
use std::path::PathBuf;

/// The folder of a test with the particle case in it.
fn dir(name: &str, water: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_sph_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    std::fs::write(d.join("water.toml"), water).unwrap();
    d
}

/// Water in a gas of the density `gas` in a closed box of `cells` cells.
fn boxed(upper: [f64; 2], cells: [usize; 2], gas: f64, water: &str, more: &str) -> String {
    let [x, y] = upper;
    let [m, n] = cells;
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [{x:?}, {y:?}, 0.01]
cells = [{m}, {n}, 1]
[fluid]
density = {gas:?}
viscosity = 1.82e-5
[gravity]
vector = [0.0, -9.81, 0.0]
[vof]
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1.0e-3
[[vof.phase]]
name = "gas"
density = {gas:?}
viscosity = 1.82e-5
{water}
[boundary.xmin]
type = "slip-wall"
[boundary.xmax]
type = "slip-wall"
[boundary.ymin]
type = "slip-wall"
[boundary.ymax]
type = "slip-wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
algorithm = "piso"
log_every = 1000
[output]
vtkhdf = false
[verification]
require_convergence = false
{more}
"#
    )
}

fn start(text: &str, dir: &std::path::Path, out: &str) -> anyhow::Result<PathBuf> {
    let case = FlowCase::from_toml(text, dir)?;
    let out = dir.join(out);
    run(&case, "sph", &out, |_| ())?;
    Ok(out)
}

/// The named columns of a table of a run.
fn columns<const N: usize>(file: PathBuf, names: [&str; N]) -> Vec<[f64; N]> {
    let text = std::fs::read_to_string(file).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let at = names.map(|n| head.iter().position(|h| *h == n).unwrap());
    lines
        .map(|l| {
            let v: Vec<&str> = l.split(',').collect();
            at.map(|k| v[k].parse().unwrap())
        })
        .collect()
}

/// Water as particles under a gas a fifth as heavy sloshes with the period
/// of the two fluids together: the gas gets the motion of the water, and the
/// water the pressure of the gas (without it the period is 18 % shorter).
/// The potential energy is lowest at every pass of the flat surface.
#[test]
fn water_sloshes_under_a_heavy_gas() {
    let strips: String = (0..25)
        .map(|i| {
            let top = 0.5 + 0.04 * (std::f64::consts::PI * (f64::from(i) + 0.5) / 25.0).cos();
            let (a, b) = (f64::from(i) / 25.0, f64::from(i + 1) / 25.0);
            format!("{{ shape = \"box\", lower = [{a}, 0.0, 0.0], upper = [{b}, {top}, 0.0] }},")
        })
        .collect();
    let water = format!(
        r#"
case_format = "sph-0.1"
fill = [{strips}]
[sph]
dimension = 2
spacing = 0.02
gravity = [0.0, -9.81, 0.0]
max_speed = 1.5
[fluid]
density = 1000.0
viscosity = 1.0e-3
[[wall]]
name = "tank"
shape = "box"
solid = "outside"
lower = [0.0, 0.0, 0.0]
upper = [1.0, 1.0, 0.0]
[time]
end = 1.0
"#
    );
    let d = dir("slosh", &water);
    let region = "[[vof.region]]\nshape = \"field\"\nfraction = \"min(1, max(0, 0.5 + 25*(0.5 + 0.04*cos(3.141592653589793*x) - y)))\"\n[sph]\ncase = \"water.toml\"";
    let time = "[time]\nscheme = \"bdf1\"\ntime_step = 4.0e-3\nsteps = 330\n";
    let text = boxed([1.0, 1.0], [25, 25], 200.0, region, time);
    let out = start(&text, &d, "out").unwrap();
    let rows = columns(out.join("sph.csv"), ["time", "potential_energy", "lost"]);
    assert_eq!(rows.last().unwrap()[2], 0.0);
    // the lowest potential energy near a quarter and three quarters
    let k = std::f64::consts::PI;
    let exact = std::f64::consts::TAU / (9.81 * k * 800.0 / 1200.0 * (0.5 * k).tanh()).sqrt();
    let lowest = |from: f64, to: f64| {
        rows.iter()
            .filter(|r| r[0] > from * exact && r[0] < to * exact)
            .min_by(|a, b| a[1].total_cmp(&b[1]))
            .unwrap()[0]
    };
    let period = 2.0 * (lowest(0.5, 0.9) - lowest(0.1, 0.4));
    println!("period {period} s, exact {exact} s");
    assert!((period / exact - 1.0).abs() < 0.06, "{period} {exact}");
    // the volume of the water stays
    let v = columns(out.join("vof.csv"), ["volume"]);
    let (a, b) = (v[0][0], v.last().unwrap()[0]);
    assert!((b / a - 1.0).abs() < 1e-6, "{a} {b}");
    let _ = std::fs::remove_dir_all(d);
}

const FALLING: &str = r#"
case_format = "sph-0.1"
[sph]
dimension = 2
spacing = 0.01
max_speed = 4.0
domain = [[0.0, 0.0, 0.0], [0.4, 1.0, 0.0]]
gravity = [0.0, -9.81, 0.0]
[fluid]
density = 1000.0
viscosity = 1.0e-3
[[wall]]
name = "sides"
shape = "box"
solid = "outside"
lower = [0.0, -1.0, 0.0]
upper = [0.4, 2.0, 0.0]
[time]
end = 1.0
"#;

/// A drop of water on the mesh falls through a zone of particles: as many
/// go out below as came in above, they are the volume of the drop, and the
/// drop falls freely.
#[test]
fn a_drop_falls_through_the_zone() {
    let d = dir("drop", FALLING);
    let region = "[[vof.region]]\nshape = \"cylinder\"\ncentre = [0.2, 0.85, 0.005]\nradius = 0.05\n[sph]\ncase = \"water.toml\"\nlower = [0.0, 0.35, 0.0]\nupper = [0.4, 0.65, 0.01]";
    let time = "[time]\nscheme = \"bdf1\"\ntime_step = 2.0e-3\nsteps = 200\n";
    let text = boxed([0.4, 1.0], [20, 50], 1.2, region, time);
    let out = start(&text, &d, "out").unwrap();
    let rows = columns(
        out.join("sph.csv"),
        ["particles", "entered", "left", "lost"],
    );
    let [now, entered, left, lost] = *rows.last().unwrap();
    println!("{now} {entered} {left} {lost}");
    let volume = std::f64::consts::PI * 0.05 * 0.05;
    assert!((entered * 1e-4 / volume - 1.0).abs() < 0.15, "{entered}");
    assert_eq!((now + left, lost), (entered, 0.0));
    assert!(left > 0.7 * entered, "{left} of {entered} went out");
    let v = columns(out.join("vof.csv"), ["volume", "y_min", "y_max"]);
    let (a, b) = (v[0][0], v.last().unwrap()[0]);
    assert!((b / a - 1.0).abs() < 0.05, "{a} {b}");
    let _ = std::fs::remove_dir_all(d);
}

/// What `[sph]` does not go with says so (SPH007).
#[test]
fn refusals() {
    let d = dir("refused", FALLING);
    let zone = "[sph]\ncase = \"water.toml\"\nlower = [0.0, 0.35, 0.0]\nupper = [0.4, 0.65, 0.01]";
    let time = "[time]\nscheme = \"bdf1\"\ntime_step = 2.0e-3\nsteps = 2\n";
    let fails = |water: &str, more: &str, says: &str| {
        let text = boxed([0.4, 1.0], [20, 50], 1.2, water, more);
        let e = foehncraft_flow::diag::of_error(&start(&text, &d, "out").unwrap_err());
        assert!(e.code == "SPH007" && e.message.contains(says), "{e:?}");
    };
    fails(zone, &time.replace("bdf1", "bdf2"), "bdf1");
    fails(&zone.replace("0.35", "0.01"), time, "from the edge");
    fails(&zone.replace("0.35", "0.75"), time, "below");
    let full = format!(
        "[[vof.region]]\nshape = \"box\"\nlower = [-1.0, -1.0, -1.0]\nupper = [2.0, 0.9, 1.0]\n{zone}"
    );
    fails(&full, time, "the particles have 0.0000e0");
    let water = "[time]\nend = 1.0\n[[fill]]\nshape = \"box\"\nlower = [0.0, 0.0, 0.0]\nupper = [0.4, 0.9, 0.0]\n";
    std::fs::write(
        d.join("water.toml"),
        FALLING.replace("[time]\nend = 1.0\n", water),
    )
    .unwrap();
    fails(&full, time, "free surface");
    // several fluids as particles have no flow around them
    let air = "[fluids.air]\ndensity = 1.2\n[time]\nend = 1.0\n";
    std::fs::write(
        d.join("water.toml"),
        FALLING.replace("[time]\nend = 1.0\n", air),
    )
    .unwrap();
    fails(zone, time, "several fluids");
    // nor has the surface tension of particles
    std::fs::write(
        d.join("water.toml"),
        FALLING.replace(
            "viscosity = 1.0e-3\n",
            "viscosity = 1.0e-3\nsurface_tension = 0.072\n",
        ),
    )
    .unwrap();
    fails(zone, time, "surface_tension");
    // nor a reference density, which is for a container full of particles
    std::fs::write(
        d.join("water.toml"),
        FALLING
            .replace(
                "spacing = 0.01\n",
                "spacing = 0.01\nreference_density = 500.0\n",
            )
            .replace(
                "viscosity = 1.0e-3\n",
                "viscosity = 1.0e-3\npressure = 100.0\n",
            ),
    )
    .unwrap();
    fails(zone, time, "inside a finite-volume flow");
    let _ = std::fs::remove_dir_all(d);
}
