//! Porous plan stage PM3 (D273 to D275): the heat transfer of honeycomb
//! channels from the developing flow per brick or from a table, the
//! storage outputs (stored heat, utilisation, thermocline), the
//! frozen-flow march of a porous matrix and the contact of the matrix with
//! a solid housing.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::porous::developing_nusselt;
use foehncraft_flow::porous_energy::PorousHeat;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn run_in(text: &str, name: &str, dir: &Path) -> FlowReport {
    let out = std::env::temp_dir().join(format!(
        "foehncraft_porous_pm3_{name}_{}",
        std::process::id()
    ));
    let case = FlowCase::from_toml(text, dir).unwrap();
    let rep = run(&case, name, &out, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&out);
    rep
}

fn run_case(text: &str, name: &str) -> FlowReport {
    run_in(text, name, &cases())
}

fn porous(rep: &FlowReport) -> Vec<PorousHeat> {
    rep.solves[0]
        .scalars
        .iter()
        .find_map(|x| x.energy.as_ref())
        .expect("an energy balance")
        .porous
        .clone()
}

/// A duct filled with honeycomb bricks along x: air at `u` m/s, the
/// heat transfer keys given in `transfer`.
fn duct(u: f64, transfer: &str) -> String {
    format!(
        r#"
case_format = "0.6"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.6, 0.02, 0.01]
cells = [30, 1, 1]
zones = [{{ name = "stack", lower = [0.0, 0.0, 0.0], upper = [0.6, 0.02, 0.01] }}]

[materials.ceramic]
kind = "solid"
description = "a ceramic matrix (chosen values)"
density = 2300.0
specific_heat = 900.0
conductivity = 2.0

[fluid]
density = 1.2
viscosity = 1.8e-5
specific_heat = 1005.0
conductivity = 0.026

[regions.stack]
kind = "porous"
zones = ["stack"]
axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
[regions.stack.porous]
solid = "ceramic"
{transfer}

[energy]
initial = 300.0

[initial]
velocity = [{u:?}, 0.0, 0.0]

[boundary.xmin]
type = "velocity-inlet"
velocity = [{u:?}, 0.0, 0.0]
[boundary.xmin.energy]
temperature = 400.0
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "slip-wall"
[boundary.ymin.energy]
heat_flux = 0.0
[boundary.ymax]
type = "slip-wall"
[boundary.ymax.energy]
heat_flux = 0.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[time]
scheme = "bdf2"
time_step = 5.0
end_time = 20.0

[solver]
outer_iterations = 10

[verification]
require_convergence = false

[output]
wall_csv = false
vtkhdf = false
"#
    )
}

const BRICK: &str = "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }";

/// Re and Pr of the channels of `duct` at speed `u`.
fn channel(u: f64) -> (f64, f64) {
    let eps = (6.9f64 / 13.6).powi(2);
    let re = 1.2 * u * 6.9e-3 / (eps * 1.8e-5);
    let pr = 1.8e-5 * 1005.0 / 0.026;
    (re, pr)
}

#[test]
fn the_developing_nusselt_number_has_its_limits() {
    // long bricks: fully developed 2.98
    assert!((developing_nusselt(1.0e6, 0.7, true) - 2.98).abs() < 1e-6);
    assert!((developing_nusselt(f64::INFINITY, 0.7, true) - 2.98).abs() < 1e-12);
    // short bricks: the Lévêque term C x*^(−1/3) (thermal) dominates
    let c = foehncraft_flow::porous::leveque_coefficient();
    let x = 1.0e-6;
    let r = developing_nusselt(x, 0.7, false) / (c * x.powf(-1.0 / 3.0));
    assert!((r - 1.0).abs() < 1e-6, "{r}");
    // the developing velocity adds heat transfer, falling with x*
    let mut last = f64::INFINITY;
    for &x in &[1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.5, 2.0] {
        let s = developing_nusselt(x, 0.7, true);
        let t = developing_nusselt(x, 0.7, false);
        assert!(s > t && s < last, "x* {x}: {s} {t}");
        last = s;
    }
    // the brick of the plan: Re 430, Pr 0.7, 150 mm over 6.9 mm (x* ≈ 0.07)
    let nu = developing_nusselt(0.15 / (6.9e-3 * 430.0 * 0.7), 0.7, true);
    assert!(nu > 3.8 && nu < 4.3, "{nu}");
}

#[test]
fn the_honeycomb_takes_the_developing_flow_per_brick() {
    for &u in &[0.05, 0.2] {
        let rep = run_case(&duct(u, BRICK), "developing");
        let p = &porous(&rep)[0];
        let (re, pr) = channel(u);
        let xs = 0.15 / (6.9e-3 * re * pr);
        let want = developing_nusselt(xs, pr, true);
        let nu = p.nusselt_mean.expect("Nu of the developing flow");
        let got_re = p.reynolds_mean.unwrap();
        assert!((got_re / re - 1.0).abs() < 1e-6, "Re {got_re} against {re}");
        assert!((nu / want - 1.0).abs() < 1e-6, "Nu {nu} against {want}");
    }
    // only the temperature profile restarts: lower
    let rep = run_case(
        &duct(
            0.2,
            "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15, development = \
             \"thermal\" }",
        ),
        "thermal",
    );
    let (re, pr) = channel(0.2);
    let want = developing_nusselt(0.15 / (6.9e-3 * re * pr), pr, false);
    let nu = porous(&rep)[0].nusselt_mean.unwrap();
    assert!((nu / want - 1.0).abs() < 1e-6, "Nu {nu} against {want}");
    // a fixed Nusselt number keeps its value (and reports no flow Nu)
    let rep = run_case(
        &duct(
            0.2,
            "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15, nusselt = 2.98 }",
        ),
        "fixed",
    );
    assert!(porous(&rep)[0].nusselt_mean.is_none());
}

#[test]
fn a_nusselt_table_is_interpolated_and_its_range_is_reported() {
    let dir = std::env::temp_dir().join(format!("foehncraft_pm3_table_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("brick.toml"),
        "source = \"chosen values\"\nreynolds = [100.0, 1000.0]\ntemperature = [250.0, 450.0]\n\
         nusselt = [[4.0, 8.0], [5.0, 9.0]]\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("high.toml"),
        "reynolds = [1000.0, 2000.0]\nnusselt = [6.0, 7.0]\n",
    )
    .unwrap();
    let u = 0.2;
    let (re, _) = channel(u);
    let text = duct(
        u,
        "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }\ntable = \"brick.toml\"",
    );
    let rep = run_in(&text, "table", &dir);
    let p = &porous(&rep)[0];
    // Nu linear in ln Re and in T, at the cell's gas temperature: between
    // the row at 300 K (gas start) and at 400 K (inlet), volume mean
    let w = (re / 100.0).ln() / 10.0f64.ln();
    let at = |t: f64| {
        let f = (t - 250.0) / 200.0;
        (4.0 + 4.0 * w) * (1.0 - f) + (5.0 + 4.0 * w) * f
    };
    let nu = p.nusselt_mean.unwrap();
    let tg = p.gas_mean;
    assert!(
        (nu - at(tg)).abs() < 0.05,
        "Nu {nu} against {} at {tg} K",
        at(tg)
    );
    assert!(rep.warnings.iter().all(|d| d.code != "POR004"));
    // a table above the channel Re: the end value and a warning
    let text = duct(
        u,
        "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15 }\ntable = \"high.toml\"",
    );
    let rep = run_in(&text, "table_high", &dir);
    assert!((porous(&rep)[0].nusselt_mean.unwrap() - 6.0).abs() < 1e-12);
    assert!(
        rep.warnings.iter().any(|d| d.code == "POR004"),
        "{:?}",
        rep.warnings
    );
    // contradicting keys
    let text = duct(
        u,
        "honeycomb = { channel = 6.9e-3, pitch = 13.6e-3, length = 0.15, nusselt = 3.0 }\n\
         table = \"high.toml\"",
    );
    let e = FlowCase::from_toml(&text, &dir).unwrap_err().to_string();
    assert!(e.contains("give one of"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

// ---- Schumann's bed (as in porous_energy.rs) -------------------------------

fn i0e(z: f64) -> f64 {
    let (mut term, mut sum) = (1.0, 1.0);
    let q = 0.25 * z * z;
    for k in 1..400 {
        term *= q / (k * k) as f64;
        sum += term;
        if term < 1e-17 * sum {
            break;
        }
    }
    sum * (-z).exp()
}

fn schumann_j(x: f64, y: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let n = 2000;
    let h = x / n as f64;
    let f = |s: f64| {
        let z = 2.0 * (y * s).sqrt();
        (-(y + s) + z).exp() * i0e(z)
    };
    let mut sum = f(0.0) + f(x);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i as f64 * h);
    }
    1.0 - sum * h / 3.0
}

/// The matrix temperature of Schumann's bed (0 to 1) at x, t.
fn schumann_matrix(x: f64, t: f64) -> f64 {
    let (eps, u, ha, cs) = (0.4, 0.1, 10.0 * 60.3, 0.6 * 2300.0 * 900.0);
    let rho_c_u = 1.2 * 1005.0 * u;
    let eta = ha * (t - eps * x / u) / cs;
    if eta < 0.0 {
        return 0.0;
    }
    1.0 - schumann_j(eta, ha * x / rho_c_u)
}

fn schumann_text(extra: &str, energy: &str) -> String {
    let text = std::fs::read_to_string(cases().join("porous_schumann.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let t = text.replace(
        "source = \"chosen values for the exact check (Schumann 1929)\"",
        &format!("source = \"chosen values for the exact check (Schumann 1929)\"\n{extra}"),
    );
    let t = t.replace(
        "[energy]\ninitial = 300.0",
        &format!("[energy]\ninitial = 300.0\n{energy}"),
    );
    t.replace("fields_times = [1000.0, 2000.0]\n", "vtkhdf = false\n")
}

#[test]
fn the_storage_outputs_follow_schumanns_bed() {
    let text = schumann_text("storage = { hot = 400.0, cold = 300.0 }", "");
    let rep = run_case(&text, "storage");
    let st = porous(&rep)[0].storage.expect("storage figures");
    let end = 3000.0;
    // exact: the front where the matrix is half way, the utilisation
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..50 {
        let m = 0.5 * (lo + hi);
        if schumann_matrix(m, end) > 0.5 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let front = 0.5 * (lo + hi);
    let n = 200;
    let util: f64 = (0..n)
        .map(|i| schumann_matrix((i as f64 + 0.5) / n as f64, end))
        .sum::<f64>()
        / n as f64;
    assert!(
        (st.front - front).abs() < 0.02,
        "front {} against {front}",
        st.front
    );
    assert!(
        (st.utilisation - util).abs() < 0.01,
        "utilisation {} against {util}",
        st.utilisation
    );
    let q = st.utilisation * 0.6 * 2300.0 * 900.0 * 100.0 * (1.0 * 0.1 * 0.01);
    assert!((st.stored_heat / q - 1.0).abs() < 1e-9);
    assert!(st.thickness > 0.0 && st.thickness <= 1.0 + 1e-9);
    assert!((st.length - 1.0).abs() < 1e-9);
}

#[test]
fn the_frozen_flow_march_carries_a_porous_matrix() {
    // the march with the step of the flow reproduces the coupled run (its
    // first frozen step is BDF1, D118: a difference of about 1e-4 K)
    let coupled = run_case(&schumann_text("", ""), "coupled");
    let frozen = run_case(
        &schumann_text(
            "",
            "[energy.frozen_flow]\ntime_step = 15.0\nwindow_steps = 2",
        ),
        "frozen15",
    );
    let (a, b) = (&porous(&coupled)[0], &porous(&frozen)[0]);
    assert!((a.matrix_mean - b.matrix_mean).abs() < 1e-3, "{a:?} {b:?}");
    let fz = frozen.solves[0]
        .transient
        .as_ref()
        .unwrap()
        .frozen_flow
        .clone()
        .expect("a frozen-flow summary");
    assert!(fz.frozen_steps > 100, "{fz:?}");
    // four times the step: the exact stored heat within 1 %
    let long = run_case(
        &schumann_text(
            "storage = { hot = 400.0, cold = 300.0 }",
            "[energy.frozen_flow]\ntime_step = 60.0\nwindow_steps = 2",
        ),
        "frozen60",
    );
    let st = porous(&long)[0].storage.unwrap();
    let n = 200;
    let util: f64 = (0..n)
        .map(|i| schumann_matrix((i as f64 + 0.5) / n as f64, 3000.0))
        .sum::<f64>()
        / n as f64;
    assert!(
        (st.utilisation / util - 1.0).abs() < 0.01,
        "{} against {util}",
        st.utilisation
    );
}

#[test]
fn the_matrix_conducts_into_a_solid_housing() {
    let text = CONTACT;
    the_contact_case(text);
}

/// A run of the conjugate porous case continued from a restart file
/// carries the matrix temperature (`cht_matrix_temperature`) and ends as
/// the run without it.
#[cfg(feature = "hdf5")]
#[test]
fn a_conjugate_restart_carries_the_matrix() {
    let parse = |t: &str| FlowCase::from_toml(t, &cases()).unwrap();
    let out = |l: &str| {
        std::env::temp_dir().join(format!("foehncraft_pm3_rs_{l}_{}", std::process::id()))
    };
    let (w, a, b) = (out("whole"), out("a"), out("b"));
    let rw = run(&parse(CONTACT), "whole", &w, |_| {}).unwrap();
    let mut first = parse(CONTACT);
    first.time.as_mut().unwrap().end_time = Some(1000.0);
    first.run.restart_final = true;
    run(&first, "a", &a, |_| {}).unwrap();
    let mut second = parse(CONTACT);
    second.run.restart = Some(a.join("restart.h5"));
    let rb = run(&second, "b", &b, |_| {}).unwrap();
    let (pw, pb) = (&porous(&rw)[0], &porous(&rb)[0]);
    assert!(
        (pw.matrix_mean - pb.matrix_mean).abs() < 1e-9 * pw.matrix_mean,
        "{} against {}",
        pw.matrix_mean,
        pb.matrix_mean
    );
    for d in [w, a, b] {
        let _ = std::fs::remove_dir_all(d);
    }
}

const CONTACT: &str = r#"
case_format = "0.6"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.2, 0.1, 0.01]
cells = [8, 4, 1]
zones = [
  { name = "bed", lower = [0.0, 0.0, 0.0], upper = [0.1, 0.1, 0.01] },
  { name = "wall", lower = [0.1, 0.0, 0.0], upper = [0.2, 0.1, 0.01] },
]

[materials.ceramic]
kind = "solid"
description = "a ceramic matrix (chosen values)"
density = 2300.0
specific_heat = 900.0
conductivity = 2.0

[materials.steel]
kind = "solid"
description = "a steel housing (chosen values)"
density = 7800.0
specific_heat = 500.0
conductivity = 15.0

[fluid]
density = 1.2
viscosity = 1.8e-5
specific_heat = 1005.0
conductivity = 0.026

[regions.bed]
kind = "porous"
zones = ["bed"]
[regions.bed.porous]
viscous = 1.0e6
porosity = 0.4
solid = "ceramic"
heat_transfer_coefficient = 20.0
specific_area = 100.0
solid_initial = 400.0

[regions.housing]
kind = "solid"
zones = ["wall"]
material = "steel"
[regions.housing.initial]
temperature = 300.0

[energy]
initial = 400.0

[boundary.xmin]
type = "wall"
[boundary.xmin.energy]
heat_flux = 0.0
[boundary.xmax]
type = "wall"
[boundary.xmax.energy]
heat_flux = 0.0
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
heat_flux = 0.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
heat_flux = 0.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[time]
scheme = "bdf2"
time_step = 20.0
end_time = 2000.0

[solver]
outer_iterations = 5

[solver.energy]
tolerance = 1e-12

[verification]
require_convergence = false

[output]
wall_csv = false
vtkhdf = false
"#;

fn the_contact_case(text: &str) {
    let rep = run_case(text, "contact");
    let p = &porous(&rep)[0];
    let q = p.contact.expect("the contact heat");
    assert!(q > 0.0, "the warm matrix heats the housing: {q}");
    let e = rep.solves[0]
        .scalars
        .iter()
        .find_map(|x| x.energy.as_ref())
        .unwrap();
    // the matrix as a region: heat from the gas and from the housing
    // against its storage
    let m = e
        .regions
        .iter()
        .find(|r| r.region == "bed matrix")
        .expect("the matrix account");
    let inflow = m.gas_heat.unwrap() + m.solid_heat.unwrap();
    assert!(
        (inflow - m.storage).abs() < 1e-6 * m.storage.abs().max(1e-3),
        "matrix balance {inflow} against {}",
        m.storage
    );
    assert!(
        rep.solves[0]
            .transient
            .as_ref()
            .unwrap()
            .heat_relative_max
            .unwrap()
            < 1e-8
    );
}
