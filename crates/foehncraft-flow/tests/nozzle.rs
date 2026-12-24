//! The exit of a nozzle (`[[output.nozzle]]`, step 36 stage CV4, D475):
//! the coefficients of a plug flow and of a parabolic profile, the mass
//! and momentum of a two-fluid flow through a plane, and the injector of a
//! spray that reads the file of the run.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_particles::nozzle::NozzleFile;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_nozzle_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A steady duct of 0.1 m height and 0.05 m depth, with its exit twice: the
/// outlet and the plane x = 0.3.
const DUCT: &str = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.4, 0.1, 0.05]
cells = [16, 20, 1]
[fluid]
density = 800.0
viscosity = 2.0
pressure_values = "absolute"
[initial]
velocity = [1.0, 0.0, 0.0]
[boundary.xmin]
type = "velocity-inlet"
velocity = [INFLOW, 0.0, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 2.0e5
[boundary.ymin]
type = "SIDES"
[boundary.ymax]
type = "SIDES"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
max_iterations = 400
[verification]
require_convergence = false
[output]
vtkhdf = false
[[output.nozzle]]
name = "end"
exit = "xmax"
inlet = "xmin"
outlet = "xmax"
flow_share = 0.5
[[output.nozzle]]
name = "inside"
exit = { point = [0.3, 0.05, 0.0], normal = [2.0, 0.0, 0.0] }
inlet = "xmin"
outlet = "xmax"
"#;

fn duct(inflow: &str, sides: &str) -> String {
    DUCT.replace("INFLOW", inflow).replace("SIDES", sides)
}

fn nozzles(text: &str, name: &str) -> NozzleFile {
    let dir = out(name);
    let case = FlowCase::from_toml(text, &dir).unwrap();
    run(&case, name, &dir, |_| {}).unwrap();
    NozzleFile::read(&dir.join("nozzle.json")).unwrap()
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol * b.abs(), "{what}: {a} against {b}");
}

/// A plug flow without losses: every coefficient is 1, and half of the
/// hole in the mesh gives twice its flow.
#[test]
fn a_plug_flow_has_no_losses() {
    let f = nozzles(&duct("1.5", "symmetry"), "plug");
    let (end, inside) = (&f.nozzles[0], &f.nozzles[1]);
    assert_eq!((end.name.as_str(), inside.name.as_str()), ("end", "inside"));
    for (n, share) in [(end, 0.5), (inside, 1.0)] {
        let area = 0.1 * 0.05 / share;
        close(n.area, area, 1e-12, "area");
        close(n.mass_flow, 800.0 * 1.5 * area, 1e-8, "mass flow");
        close(n.momentum_flux, 800.0 * 2.25 * area, 1e-8, "momentum");
        close(n.discharge_coefficient, 1.0, 1e-6, "C_d");
        close(n.velocity_coefficient, 1.0, 1e-6, "C_v");
        close(n.area_contraction, 1.0, 1e-8, "C_a");
        close(n.downstream_pressure, 2.0e5, 1e-12, "absolute pressure");
        assert_eq!((n.vapour_fraction, n.samples), (0.0, 1));
        assert!(n.k.is_none() && n.vapour_pressure.is_none() && n.cavitation_number.is_none());
    }
}

/// The parabolic profile of a plane channel: C_a = 5/6, the mean velocity
/// squared over the mean square.
#[test]
fn a_parabola_contracts_to_five_sixths() {
    let f = nozzles(
        &duct("\"6 * (y / 0.1) * (1 - y / 0.1)\"", "wall"),
        "parabola",
    );
    for n in &f.nozzles {
        close(n.area_contraction, 5.0 / 6.0, 5e-3, &n.name);
        close(
            n.discharge_coefficient,
            n.area_contraction * n.velocity_coefficient,
            1e-12,
            "C_d",
        );
    }
}

/// Water with bubbles that rise faster: mass and momentum are the sums
/// over both phases with their own fractions and velocities.
#[test]
fn both_phases_carry_mass_and_momentum() {
    let cases = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
    let mut text = std::fs::read_to_string(cases.join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    text += "\n[[output.nozzle]]\nname = \"a\"\nexit = { point = [0.0, 0.1, 0.0], normal = \
             [0.0, 1.0, 0.0] }\ninlet = \"ymin\"\noutlet = \"ymax\"\nfrom = 0.39\n";
    let dir = out("column");
    let case = FlowCase::from_toml(&text, &cases).unwrap();
    let report = run(&case, "column", &dir, |_| {}).unwrap();
    let f = NozzleFile::read(&dir.join("nozzle.json")).unwrap();
    let n = &f.nozzles[0];
    // the filled column: α, the water and the bubble speed of its rows
    let ut = 2.0_f64.sqrt() * (9.81_f64 * 997.0 * 0.072).powf(0.25) / 998.2_f64.sqrt();
    let j_g = 0.05 * (0.5 + ut);
    let j_l = 0.95 * 0.5;
    let area = 0.02 * 0.001;
    close(n.area, area, 1e-10, "area");
    close(
        n.mass_flow,
        (998.2 * j_l + 1.2 * j_g) * area,
        1e-3,
        "mass flow",
    );
    let a = n.vapour_fraction;
    close(a, 0.0504, 0.01, "gas fraction");
    close(
        n.momentum_flux,
        (998.2 * j_l * j_l / (1.0 - a) + 1.2 * j_g * j_g / a) * area,
        1e-3,
        "momentum",
    );
    // the samples of the last 5 or 6 steps, the rows of nozzle.csv, the
    // summary of the run
    assert!((5..=6).contains(&n.samples), "{}", n.samples);
    let csv = std::fs::read_to_string(dir.join("nozzle.csv")).unwrap();
    assert_eq!(csv.lines().filter(|l| !l.starts_with('#')).count(), 201);
    assert!(csv.contains("step,time,a.mass_flow,a.momentum_flux"));
    assert_eq!(report.solves.last().unwrap().nozzles, f.nozzles);
}

#[test]
fn refusals() {
    let base = duct("1.5", "symmetry");
    let code = |from: &str, to: &str| {
        let text = base.replacen(from, to, 1);
        assert_ne!(text, base, "{from}");
        let dir = out("refused");
        let e = match FlowCase::from_toml(&text, &dir) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &dir, |_| {}).expect_err(to),
        };
        diag::of_error(&e).code.to_string()
    };
    for (from, to) in [
        ("exit = \"xmax\"", "exit = \"ymax\""),
        ("exit = \"xmax\"", "exit = \"nowhere\""),
        ("name = \"end\"", "name = \"inside\""),
        ("name = \"end\"", "name = \"a b\""),
        ("flow_share = 0.5", "flow_share = 1.5"),
        ("inlet = \"xmin\"", "inlet = \"xmax\""),
        ("normal = [2.0, 0.0, 0.0]", "normal = [0.0, 0.0, 0.0]"),
        ("normal = [2.0, 0.0, 0.0]", "normal = [1.0, 1.0, 0.0]"),
        ("point = [0.3,", "point = [0.31,"),
    ] {
        assert_eq!(code(from, to), "NOZ001", "{to}");
    }
}

/// The spray of a case takes the hole from the file of the nozzle run; a
/// key of the injector wins over the file.
#[test]
fn an_injector_reads_the_file() {
    let dir = out("spray");
    let duct_dir = out("spray_nozzle");
    // cases on the heap: several of them overflow the 2 MB stack of a test
    // thread in an unoptimised build
    let case = Box::new(
        FlowCase::from_toml(
            &duct("\"6 * (y / 0.1) * (1 - y / 0.1)\"", "wall"),
            &duct_dir,
        )
        .unwrap(),
    );
    run(&case, "nozzle", &duct_dir, |_| {}).unwrap();
    std::fs::copy(duct_dir.join("nozzle.json"), dir.join("nozzle.json")).unwrap();
    let n = NozzleFile::read(&dir.join("nozzle.json")).unwrap().nozzles[0].clone();
    let spray = |keys: &str| {
        let text = format!(
            "[mesh.generate]\ntype = \"hex\"\nupper = [1.0, 1.0, 1.0]\ncells = [4, 4, 4]\n\
             [fluid]\ndensity = 1.2\nviscosity = 1.8e-5\n\
             [boundary.xmin]\ntype = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]\n\
             [boundary.xmax]\ntype = \"static-pressure-outlet\"\npressure = 1.0e5\n\
             [boundary.ymin]\ntype = \"wall\"\n[boundary.ymax]\ntype = \"wall\"\n\
             [boundary.zmin]\ntype = \"wall\"\n[boundary.zmax]\ntype = \"wall\"\n\
             [time]\ntime_step = 0.01\nend_time = 0.02\n\
             [spray.liquid]\ndensity = 800.0\n\
             [[spray.injector]]\nname = \"i\"\nposition = [0.1, 0.5, 0.5]\n\
             direction = [1.0, 0.0, 0.0]\nparcels_per_second = 1000.0\n\
             nozzle_file = \"nozzle.json\"\n{keys}\n"
        );
        let c = FlowCase::from_toml(&text, &dir).map(Box::new)?;
        run(&c, "spray", &dir.join("out"), |_| {})?;
        anyhow::Ok(c)
    };
    // two holes in the file: the injector names one
    let e = format!("{:#}", spray("").unwrap_err());
    assert!(e.contains("nozzle_name"), "{e}");
    let c = spray("nozzle_name = \"end\"").unwrap();
    let i = &c.spray.injectors[0];
    assert_eq!(i.hole_diameter, Some(n.hole_diameter));
    assert_eq!(i.area_contraction, n.area_contraction);
    assert_eq!(i.mass_flow, n.mass_flow);
    // the parcels leave with the mean velocity of the momentum flux
    let speed = n.mass_flow / (800.0 * n.area_contraction * n.area);
    close(speed, n.exit_velocity, 1e-12, "exit velocity");
    let c = spray(
        "nozzle_name = \"end\"\narea_contraction = 0.9\nrate_shape = [[0.0, 0.0], [0.01, 1.0], \
         [0.02, 0.5]]",
    )
    .unwrap();
    let i = &c.spray.injectors[0];
    assert_eq!(i.area_contraction, 0.9);
    assert_eq!(
        i.rate,
        [[0.0, 0.0], [0.01, n.mass_flow], [0.02, 0.5 * n.mass_flow]]
    );
    let e = spray("nozzle_name = \"end\"\nmass_flow = 1.0\nrate_shape = [[0.0, 1.0]]").unwrap_err();
    assert!(format!("{e:#}").contains("rate_shape"), "{e:#}");
}
