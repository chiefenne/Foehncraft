//! The Peng-Robinson mixture in the low-Mach gas solver (Spray A, SA5,
//! D317; `[species] equation_of_state = "peng-robinson"`).
//!
//! - A box where liquid n-dodecane evaporates whole into hot nitrogen at
//!   6 MPa ends on the adiabatic mixing line of the equation of state
//!   (`realfluid::Streams`, VA.4), in temperature and density; with the
//!   ideal gas on the ideal line.
//! - The setting checks.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_kernels::realfluid::{MAX, Mixing, MixingPoint, Mixture, Streams, fuels, gases};
use foehncraft_kernels::species::R;
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("foehncraft_real_mix_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// n-dodecane at 363 K into nitrogen at 900 K and 6 MPa in one cell with an
/// outlet: the gas that is pushed out leaves with the state of the cell, so
/// enthalpy and composition stay on the mixing line.
const HOT_BOX: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [0.02, 0.02, 0.02]
cells = [1, 1, 1]
[materials.gas]
kind = "gas"
molar_mass = 0.0280134
density = { form = "ideal-gas", source = "ideal gas" }
viscosity = 3.9e-5
specific_heat = 1153.0
conductivity = 0.0613
[fluid]
material = "gas"
temperature = 900.0
pressure_values = "gauge"
operating_pressure = 6.0e6
[initial]
velocity = [0.0, 0.0, 0.0]
[energy]
initial = 900.0
density = "variable"
[species]
names = ["NC12H26", "N2"]
equation_of_state = "EOS"
initial = { mass_fractions = { NC12H26 = 0.0, N2 = 1.0 } }
diffusion = "schmidt"
schmidt = { NC12H26 = 2.2, N2 = 0.7 }
[boundary.xmin]
type = "slip-wall"
[boundary.xmax]
type = "slip-wall"
[boundary.ymin]
type = "slip-wall"
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.zmin]
type = "slip-wall"
[boundary.zmax]
type = "slip-wall"
[output]
vtkhdf = false
wall_csv = false
[time]
scheme = "bdf1"
time_step = 1e-4
end_time = 5e-3
[spray.liquid]
library = "n-dodecane"
temperature = 363.0
vapour = "NC12H26"
[[spray.injector]]
name = "cloud"
position = [0.01, 0.01, 0.01]
direction = [1.0, 0.0, 0.0]
speed = 0.01
mass_flow = LIQUID
diameter = 1e-5
parcels_per_second = 1e6
start = 0.0
end = 1e-4
[spray.evaporation]
model = "abramzon-sirignano"
equilibrium = "peng-robinson"
[spray.evaporation.peng_robinson]
ambient = { N2 = 1.0 }
[spray.coupling]
mode = "two-way"
passes = "converged"
tolerance = 1e-8
max_passes = 20
[solver]
tolerance = 1e-10
max_iterations = 300
[verification]
require_convergence = false
"#;

/// The state of the mixing line of the two streams at the mixture fraction
/// `z`.
fn line(z: f64, model: Mixing) -> MixingPoint {
    let fuel = fuels::N_DODECANE;
    let n2 = foehncraft_flow::species::database()["N2"].kernel();
    let mut mix = Mixture::new(&[fuel.component, gases::N2]);
    mix.set_k(0, 1, fuel.k_with("N2"));
    let ideal = |i: usize, t: f64| {
        let d = if i == 0 { &fuel.ideal_gas } else { &n2 };
        R * t * d.h_over_rt(t)
    };
    let mut gas = [0.0; MAX];
    gas[1] = 1.0;
    Streams {
        mix: &mix,
        ideal: &ideal,
        p: 6.0e6,
        t_fuel: 363.0,
        t_gas: 900.0,
        gas,
    }
    .point(z, model)
}

/// (temperature, fuel mass fraction, density) of the box at the end.
fn end(eos: &str, liquid: f64) -> (f64, f64, f64) {
    let d = out(&format!("{eos}_{liquid}"));
    let text = HOT_BOX
        .replace("EOS", eos)
        .replace("LIQUID", &format!("{liquid}"));
    let case = FlowCase::from_toml(&text, Path::new(".")).unwrap();
    let r = run(&case, eos, &d, |_| {}).unwrap();
    let s = r.solves.last().unwrap();
    assert!(s.spray.as_ref().unwrap().in_flow_kg < 1e-12, "liquid left");
    let of = |n: &str| {
        let x = s.scalars.iter().find(|x| x.name == n).unwrap();
        0.5 * (x.min + x.max)
    };
    let out = (
        of("temperature"),
        of("Y_NC12H26"),
        s.density.as_ref().unwrap().rho_max,
    );
    let _ = std::fs::remove_dir_all(&d);
    out
}

#[test]
fn an_evaporating_box_ends_on_the_mixing_line() {
    for liquid in [0.0912, 0.45] {
        for (eos, model) in [
            ("ideal-gas", Mixing::Ideal),
            ("peng-robinson", Mixing::Frozen),
        ] {
            let (t, y, rho) = end(eos, liquid);
            let p = line(y, model);
            eprintln!(
                "{eos}: Y {y:.4}: T {t:.2} K, line {:.2}; rho {rho:.3}, line {:.3}",
                p.t, p.rho
            );
            assert!(!p.split);
            assert!((t - p.t).abs() < 3.0, "{t} K against {} K", p.t);
            assert!((rho / p.rho - 1.0).abs() < 5e-3, "{rho} against {}", p.rho);
        }
    }
}

#[test]
fn the_keys_are_checked() {
    let text = HOT_BOX
        .replace("LIQUID", "0.09")
        .replace("EOS", "peng-robinson");
    let refused = |text: &str, word: &str| {
        let e = FlowCase::from_toml(text, Path::new("."))
            .and_then(|c| run(&c, "refused", &out("refused"), |_| {}).map(|_| ()))
            .expect_err(word);
        assert!(e.to_string().contains(word), "{e}");
    };
    refused(&text.replace("density = \"variable\"\n", ""), "variable");
    refused(
        &text.replace(
            "equation_of_state = \"peng-robinson\"\n",
            "k_ij = { \"NC12H26-N2\" = 0.2 }\n",
        ),
        "k_ij",
    );
    refused(
        &text.replace(
            "equation_of_state = \"peng-robinson\"\n",
            "equation_of_state = \"peng-robinson\"\nk_ij = { \"NC12H26-O2\" = 0.2 }\n",
        ),
        "NC12H26-O2",
    );
}
