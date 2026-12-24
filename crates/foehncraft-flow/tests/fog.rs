//! Fog in the gas (fog track C2, `[fog]`): a closed box of humid air at
//! 300 K and a saturation ratio of 3 forms fog (nucleation sped up by
//! `factor`) until the gas is near saturation; water and energy are kept to
//! round-off (the latent heat is the row `reaction heat release`), and the
//! checks FOG001 refuse what does not work yet.

use foehncraft_flow::balance::names;
use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::first_law::Group;
use std::path::Path;

const BOX: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.1, 0.1, 0.01]
cells = [4, 4, 1]

[fluid]
density = 1.1
viscosity = 1.8e-5
specific_heat = 1010.0
conductivity = 0.026
operating_pressure = 101325.0
pressure_values = "gauge"

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = 300.0

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = { mass_fractions = { H2O = 0.068, O2 = 0.217, N2 = 0.715 } }
properties = "mixture"

[fog]
factor = 1e12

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
time_step = 1e-4
end_time = 2e-2

[solver]
tolerance = 1e-8
max_iterations = 100
outer_iterations = 20
outer_tolerance = 1e-10

[verification]
require_convergence = false
"#;

fn dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf()
}

fn out(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("foehncraft_fog_{name}_{}", std::process::id()))
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_supersaturated_box_forms_fog_with_exact_books() {
    // the whole burst falls into the first step. BDF2 starts with a step of
    // BDF1, whose sources it carries on to 1.5 times their size: the box
    // ends in the same state, but the sum of the booked heat is not that of
    // the liquid. BDF1 books what forms
    let text = BOX.replace("scheme = \"bdf2\"", "scheme = \"bdf1\"");
    let case = FlowCase::from_toml(&text, &dir()).unwrap();
    let o = out("box");
    let rep = run(&case, "fog_box", &o, |_| {}).unwrap();
    let s = &rep.solves[0];
    let f = &s.balance.as_ref().unwrap().first_law[0];
    // the summary of the report is that of the last step (W): the latent
    // heat in its own row, the books exact
    assert!(
        f.rows
            .iter()
            .any(|r| r.group == Group::Source && r.name == names::REACTION_HEAT),
        "{f:#?}"
    );
    // the summary of the whole run (J) in the report: about 2 J of latent
    // heat warm the gas, the books exact
    let md = std::fs::read_to_string(o.join("flow.md")).unwrap();
    let cell = |key: &str| -> f64 {
        let l = md
            .lines()
            .find(|l| l.starts_with(key))
            .unwrap_or_else(|| panic!("{key}"));
        l.split('|')
            .nth(2)
            .unwrap()
            .trim()
            .trim_end_matches(" J")
            .parse()
            .unwrap()
    };
    let q = cell("| reaction heat release |");
    assert!(q > 1.8 && q < 2.5, "latent heat {q} J");
    // the last step on the scale of the run: the fog has formed, the box is
    // at rest and its own terms are round-off
    assert!(
        (f.balance * 1e-4).abs() < 1e-12 * q,
        "first law of the last step {:e} W",
        f.balance
    );
    let rel = cell("| relative (-) |");
    assert!(rel.abs() < 1e-10, "first law of the run {rel}");
    // the fog history: liquid formed, the gas back near saturation
    let csv = std::fs::read_to_string(o.join("fog.csv")).unwrap();
    let last: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|v| v.parse().unwrap())
        .collect();
    let (liquid, number, smax) = (last[4], last[5], last[6]);
    // the box holds 1.1e-4 kg of gas: about 0.8 % of it condenses
    assert!(liquid > 7e-7 && liquid < 1e-6, "liquid {liquid} kg");
    assert!(number > 1e10, "droplets {number}");
    assert!(smax > 1.0 && smax < 1.05, "saturation ratio {smax}");
    // water to round-off: the element accounts of the log (no inflow, the
    // imbalance in kg/s against about 1e-9 kg/s of condensation)
    let log = std::fs::read_to_string(o.join("flow.log")).unwrap();
    let mut n = 0;
    for l in log
        .lines()
        .filter(|l| l.trim_start().starts_with("element "))
    {
        let v: f64 = l
            .split("imbalance")
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(v.abs() < 1e-16, "{l}");
        n += 1;
    }
    assert_eq!(n, 3, "elements H, N, O in the log");
}

#[test]
fn the_reader_refuses_broken_fog_tables() {
    let refused = |text: &str| -> (String, String) {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        (diag::of_error(&e).code.to_string(), format!("{e:#}"))
    };
    // one outer iteration per step
    let (c, m) = refused(&BOX.replace("outer_iterations = 20", "outer_iterations = 1"));
    assert_eq!(c, "FOG001", "{m}");
    assert!(m.contains("outer_iterations"), "{m}");
    // no liquid species
    let (c, m) = refused(&BOX.replace(r#""H2O", "H2O(L)", "O2""#, r#""H2O", "O2""#));
    assert_eq!(c, "FOG001", "{m}");
    // too many nodes
    let (c, _) = refused(&BOX.replace("factor = 1e12", "nodes = 4"));
    assert_eq!(c, "FOG001");
    // a steady case
    let steady = BOX.replace(
        "[time]\nscheme = \"bdf2\"\ntime_step = 1e-4\nend_time = 2e-2\n",
        "",
    );
    let (c, _) = refused(&steady);
    assert_eq!(c, "FOG001");
    assert!(FlowCase::from_toml(BOX, &dir()).is_ok());
}

/// The box of [`BOX`] whose fog droplets above `radius` are handed over to
/// parcels (fog track C3, D400), with the time scheme `scheme`. One side
/// is a pressure outlet: the gas gives up the handed-over liquid, and a
/// closed box of constant density (or of a fixed closed-volume mass) has
/// no room for a mass sink, so gas flows in there to make up the volume.
fn handover_box(scheme: &str, radius: f64) -> String {
    BOX.replace(
        "[boundary.xmax]\ntype = \"wall\"\n[boundary.xmax.energy]\nheat_flux = 0.0\n",
        "[boundary.xmax]\ntype = \"static-pressure-outlet\"\npressure = 0.0\n",
    )
    .replace(
        "[fog]\nfactor = 1e12\n",
        &format!("[fog]\nfactor = 1e12\nhandover_radius = {radius:e}\n"),
    )
    .replace("scheme = \"bdf2\"", &format!("scheme = \"{scheme}\""))
    .replace(
        "[solver]\n",
        r#"[spray]
wall_mode = "stick"

[spray.liquid]
name = "water"
density = 998.0
specific_heat = 4181.0
temperature = 300.0
vapour = "H2O"

[spray.evaporation]
model = "ranz-marshall"

[spray.coupling]
mode = "two-way"
passes = "converged"
max_passes = 8

[solver]
"#,
    )
}

/// What a run of the handover box books.
struct Handover {
    /// Pair residuals of the run (kg, J).
    pairs: Vec<(u32, f64)>,
    /// (quantity, region, relative imbalance) of the run.
    accounts: Vec<(String, String, f64)>,
    /// Liquid handed over in the run (kg) and parcels made.
    handed: f64,
    parcels: usize,
    /// Water at the start (kg) and its change to the end, gas plus parcels
    /// (kg).
    water: f64,
    water_change: f64,
    /// The `gas + liquid` first law over the run: balance over its scale.
    gas_liquid: f64,
}

fn handover_run(name: &str, scheme: &str) -> Handover {
    let case = FlowCase::from_toml(&handover_box(scheme, 1.4e-7), &dir()).unwrap();
    let o = out(name);
    let rep = run(&case, name, &o, |_| {}).unwrap();
    let s = rep.solves.last().unwrap();
    let bal = s.balance.as_ref().expect("balance");
    let runb = bal.run.as_ref().expect("run ledger");
    let pairs = runb.pairs.iter().map(|p| (p.pair, p.residual)).collect();
    let accounts = runb
        .ledger
        .iter()
        .map(|a| (a.quantity.clone(), a.region.clone(), a.relative))
        .collect();
    let gl = bal
        .first_law_run
        .iter()
        .find(|f| f.region == foehncraft_flow::first_law::GAS_LIQUID)
        .expect("a gas + liquid first law");
    let scale = [
        gl.e_in,
        gl.e_out,
        gl.e_source.abs(),
        gl.e_work.abs(),
        gl.storage.abs(),
    ]
    .into_iter()
    .fold(0.0, f64::max);
    eprintln!(
        "{name}: {}",
        foehncraft_flow::first_law::markdown(std::slice::from_ref(gl))
    );
    let rows = |f: &str| -> Vec<Vec<f64>> {
        std::fs::read_to_string(o.join(f))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("time") && !l.starts_with("step"))
            .filter(|l| !l.starts_with('s') && !l.is_empty())
            .map(|l| {
                l.split(',')
                    .map(|v| v.parse().unwrap_or(f64::NAN))
                    .collect()
            })
            .collect()
    };
    let fog = rows("fog.csv");
    let spray = rows("spray.csv");
    let dt = 1e-4;
    let handed: f64 = fog.iter().map(|r| r[9] * dt).sum();
    let parcels: usize = fog.iter().map(|r| r[10] as usize).sum();
    // the state at the end of step k: the gas's water at the start of step
    // k + 1, the parcels of step k and those handed over at its end
    let k = fog.len() - 2;
    let water = fog[0][11];
    let end = fog[k + 1][11] + spray[k][4] + fog[k][9] * dt;
    eprintln!(
        "{name}: handed {handed:e} kg in {parcels} parcels, water {water:e} kg, change {:e} kg",
        end - water
    );
    let _ = std::fs::remove_dir_all(&o);
    Handover {
        pairs,
        accounts,
        handed,
        parcels,
        water,
        water_change: end - water,
        gas_liquid: (gl.balance - gl.numerical_dissipation) / scale,
    }
}

fn check_handover(h: &Handover) {
    assert!(h.parcels > 0 && h.handed > 0.0, "nothing handed over");
    // a good share of the fog went to the parcels
    assert!(h.handed > 1e-8, "handed {} kg", h.handed);
    // the exchanges cancel: mass and the parcels' enthalpy
    for id in [2806, 2807] {
        let r = h.pairs.iter().find(|p| p.0 == id).expect("pair").1;
        let scale = if id == 2806 {
            h.handed
        } else {
            h.handed * 4181.0 * 300.0
        };
        assert!(r.abs() < 1e-12 * scale, "pair {id}: residual {r:e}");
    }
    // the parcels' accounts and the elements of the gas close
    for (q, region, rel) in &h.accounts {
        if region == "parcels" && (q == "parcel mass" || q == "parcel enthalpy")
            || q.starts_with("element ")
            || q.starts_with("species ")
            || q == "mass" && region == "domain"
        {
            assert!(rel.abs() < 1e-9, "{q} ({region}): relative {rel:e}");
        }
    }
    eprintln!("gas + liquid first law of the run: {:e}", h.gas_liquid);
    // (the water of the gas changes also by what the outlet lets in: the
    // element accounts above hold the books of it)
    eprintln!(
        "water change, gas plus parcels: {:e} of {:e} kg",
        h.water_change, h.water
    );
    // energy: gas plus liquid (to the outer tolerance, not to round-off:
    // the liquid's sink sits on the diagonal at the iterate)
    assert!(
        h.gas_liquid.abs() < 1e-8,
        "gas + liquid first law {:e}",
        h.gas_liquid
    );
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn the_fog_hands_large_droplets_to_parcels_with_exact_books_bdf2() {
    check_handover(&handover_run("fog_handover_bdf2", "bdf2"));
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn the_fog_hands_large_droplets_to_parcels_with_exact_books_bdf1() {
    check_handover(&handover_run("fog_handover_bdf1", "bdf1"));
}

#[test]
fn the_reader_refuses_a_handover_without_its_spray() {
    let refused = |text: &str| -> (String, String) {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        (diag::of_error(&e).code.to_string(), format!("{e:#}"))
    };
    let ok = handover_box("bdf2", 5e-6);
    assert!(FlowCase::from_toml(&ok, &dir()).is_ok());
    // no spray at all
    let (c, m) = refused(&BOX.replace("factor = 1e12", "factor = 1e12\nhandover_radius = 5e-6"));
    assert_eq!(c, "FOG001", "{m}");
    assert!(m.contains("vapour"), "{m}");
    // one-way parcels
    let (c, m) = refused(&ok.replace("mode = \"two-way\"", "mode = \"one-way\""));
    assert_eq!(c, "FOG001", "{m}");
    assert!(m.contains("two-way"), "{m}");
    // a radius that is not one
    let (c, _) = refused(&ok.replace("handover_radius = 5e-6", "handover_radius = -1.0"));
    assert_eq!(c, "FOG001");
    // micrometres given as metres
    let (c, m) = refused(&ok.replace("handover_radius = 5e-6", "handover_radius = 5.0"));
    assert_eq!(c, "FOG001");
    assert!(m.contains("metres"), "{m}");
}

/// The box of [`BOX`] at a saturation ratio of 1.0185, too little for
/// homogeneous nucleation, with condensation nuclei (fog track C6):
/// 10⁹ salt nuclei per kg (median dry radius 50 nm, spread 1.8, κ = 0.6).
fn nuclei_box(scheme: &str) -> String {
    BOX.replace(
        "H2O = 0.068, O2 = 0.217, N2 = 0.715",
        "H2O = 0.0225, O2 = 0.2278, N2 = 0.7497",
    )
    .replace(
        "[fog]\nfactor = 1e12",
        "[fog]\n\n[[fog.nuclei]]\nname = \"salt\"\nnumber = 1e9\nmedian_radius = 5e-8\nspread = 1.8\nkappa = 0.6",
    )
    .replace(
        "scheme = \"bdf2\"\ntime_step = 1e-4\nend_time = 2e-2",
        &format!("scheme = \"{scheme}\"\ntime_step = 1e-2\nend_time = 1.5"),
    )
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn nuclei_activate_at_a_small_supersaturation_with_exact_books() {
    for scheme in ["bdf1", "bdf2"] {
        let case = FlowCase::from_toml(&nuclei_box(scheme), &dir()).unwrap();
        let o = out(&format!("nuclei_{scheme}"));
        let rep = run(&case, "fog_nuclei_box", &o, |_| {}).unwrap();
        // the books of the whole run close to round-off; the last step sits
        // near equilibrium, where the change of the step (the reference of
        // its relative law) is tiny, so it is held to 1e-9
        let f = &rep.solves[0].balance.as_ref().unwrap().first_law[0];
        assert!(
            f.relative.abs() < 1e-9,
            "{scheme}: first law of the last step {}",
            f.relative
        );
        let md = std::fs::read_to_string(o.join("flow.md")).unwrap();
        let run_law: f64 = md
            .lines()
            .find(|l| l.starts_with("| relative (-) |"))
            .and_then(|l| l.split('|').nth(2))
            .and_then(|v| v.trim().parse().ok())
            .expect("flow.md has the first law of the run");
        assert!(
            run_law.abs() < 1e-10,
            "{scheme}: first law of the run {run_law}"
        );
        let csv = std::fs::read_to_string(o.join("fog.csv")).unwrap();
        let rows: Vec<Vec<f64>> = csv
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("time"))
            .map(|l| l.split(',').map(|v| v.parse().unwrap()).collect())
            .collect();
        let last = rows.last().unwrap();
        // the box holds 1.1e-4 kg of gas, so 1.1e5 nuclei; at S = 1.0185
        // the nuclei above a dry radius of about 9 nm activate: 99.8 % of
        // them (log-normal, 2.9 spreads below the median)
        let (liquid, number, smax) = (last[4], last[5], last[6]);
        assert!(
            number > 0.99 * 1.1e5 && number <= 1.1e5,
            "{scheme}: droplets {number}"
        );
        // no homogeneous nucleation at this saturation
        assert!(
            rows.iter().all(|r| r[3] == 0.0),
            "{scheme}: homogeneous nucleation"
        );
        // the activation is a burst in the first step; BDF2 does not carry
        // it on as a trend (the fog fields are first order in time, C5)
        let act: f64 = rows.iter().map(|r| r[12] * 1e-2).sum();
        assert!(
            (act / number - 1.0).abs() < 1e-6,
            "{scheme}: activated {act} vs {number}"
        );
        // droplets of a few µm (not 0.1 µm of homogeneous fog), the gas
        // relaxing towards saturation
        let r = (liquid / number / (4.0 / 3.0 * std::f64::consts::PI * 998.0)).cbrt();
        assert!(r > 1.5e-6 && r < 5e-6, "{scheme}: mean radius {r}");
        assert!(smax < 1.01, "{scheme}: saturation ratio {smax}");
    }
}

#[test]
fn the_reader_refuses_broken_nuclei() {
    let bad = |from: &str, to: &str, code: &str| {
        let t = nuclei_box("bdf1").replace(from, to);
        let e = FlowCase::from_toml(&t, &dir()).unwrap_err();
        let s = format!("{e:#}");
        assert!(s.contains(code), "{to}: {s}");
    };
    bad("kappa = 0.6", "kappa = 0.0", "contact_angle");
    bad(
        "kappa = 0.6",
        "kappa = 0.6\ncontact_angle = 20.0",
        "insoluble",
    );
    bad(
        "median_radius = 5e-8",
        "median_radius = 50.0",
        "median_radius",
    );
    bad("spread = 1.8", "spread = 0.5", "spread");
    bad("name = \"salt\"", "name = \"sea salt\"", "letters");
    bad("number = 1e9", "number = -1.0", "number");
    bad(
        "kappa = 0.6",
        "kappa = 0.6\nboundary = { nowhere = 1e8 }",
        "no such boundary",
    );
    // an insoluble population with its contact angle is fine
    let t = nuclei_box("bdf1").replace("kappa = 0.6", "kappa = 0.0\ncontact_angle = 20.0");
    FlowCase::from_toml(&t, &dir()).unwrap();
}

/// A turbulent duct with the turbulence–nucleation interaction (fog track
/// C7, D488): moist air at 90 °C (Y_H2O = 0.40) through the lower half of
/// the inlet, dry air at −5 °C through the upper half; their mixing line
/// peaks at S ≈ 8, and the fog step averages over a presumed β-PDF of the
/// mixture fraction. Ten outer iterations: with four, the filling duct
/// leaves 6·10⁻⁴ of its energy unconverged in the steps, with the cell
/// mean as well (4·10⁻⁵ with ten, both closures).
const PDF_DUCT: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.2, 0.04, 0.01]
cells = [24, 8, 1]
split = [ { boundary = "xmin", axis = "y", at = 0.02, name = "cold" } ]

[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas" }
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.8e-5

[fluid]
material = "gas"
temperature = 268.15
operating_pressure = 101325.0
pressure_values = "gauge"

[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"

[initial]
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0

[energy]
initial = 268.15
density = "variable"

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = { mass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 } }
diffusion = "schmidt"
schmidt = 0.7
properties = "mixture"

[fog]
max_sub_steps = 2000

[fog.turbulence]
model = "beta-pdf"
stream = ["xmin"]

[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0
[boundary.xmin.energy]
temperature = 363.15
[boundary.xmin.species]
mass_fractions = { H2O = 0.40, O2 = 0.1399, N2 = 0.4601 }

[boundary.cold]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
turbulence_intensity = 0.1
viscosity_ratio = 50.0
[boundary.cold.energy]
temperature = 268.15
[boundary.cold.species]
mass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 }

[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0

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
scheme = "bdf1"
time_step = 1e-3
end_time = 0.03

[solver]
tolerance = 1e-6
max_iterations = 200
outer_iterations = 10

[solver.scalar]
limiter = "mlp"

[verification]
require_convergence = false
"#;

/// Reads `fog.csv` of a run as rows of numbers and the header.
fn fog_rows(o: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let csv = std::fs::read_to_string(o.join("fog.csv")).unwrap();
    let mut lines = csv.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<String> = lines.next().unwrap().split(',').map(String::from).collect();
    let rows = lines
        .map(|l| l.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    (head, rows)
}

fn run_law(o: &Path) -> f64 {
    std::fs::read_to_string(o.join("flow.md"))
        .unwrap()
        .lines()
        .find(|l| l.starts_with("| relative (-) |"))
        .and_then(|l| l.split('|').nth(2))
        .and_then(|v| v.trim().parse().ok())
        .expect("flow.md has the first law of the run")
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn the_beta_pdf_fog_mixes_two_streams_with_closed_books() {
    for variance in ["algebraic", "transported"] {
        let text = PDF_DUCT.replace(
            "stream = [\"xmin\"]",
            &format!("stream = [\"xmin\"]\nvariance = \"{variance}\""),
        );
        let case = FlowCase::from_toml(&text, &dir()).unwrap();
        let o = out(&format!("pdf_{variance}"));
        run(&case, "fog_pdf_duct", &o, |_| {}).unwrap();
        let (head, rows) = fog_rows(&o);
        let col = |name: &str| head.iter().position(|h| h == name).unwrap();
        let last = rows.last().unwrap();
        // the mixing layer integrates over the PDF and makes fog
        let cells = rows.iter().map(|r| r[col("pdf_cells")]).fold(0.0, f64::max);
        assert!(cells > 10.0, "{variance}: {cells} cells on the PDF");
        assert!(last[col("liquid_kg")] > 0.0, "{variance}: no fog liquid");
        assert!(
            rows.iter().any(|r| r[col("pdf_nucleation_s")] > 0.0),
            "{variance}: no nucleation over the PDF"
        );
        // the books close as with the cell mean (the PDF changes the
        // rates, not the way the step books them)
        let law = run_law(&o);
        assert!(law.abs() < 2e-4, "{variance}: first law of the run {law}");
    }
}

#[test]
fn the_reader_refuses_a_broken_fog_turbulence_table() {
    let bad = |from: &str, to: &str, code: &str| {
        let t = PDF_DUCT.replace(from, to);
        let e = FlowCase::from_toml(&t, &dir()).unwrap_err();
        let s = format!("{e:#}");
        assert!(s.contains(code), "{to}: {s}");
    };
    bad(
        "model = \"k-omega-sst\"\nwall_treatment = \"automatic\"",
        "model = \"laminar\"",
        "RANS",
    );
    bad("stream = [\"xmin\"]", "stream = []", "name the boundaries");
    bad(
        "stream = [\"xmin\"]",
        "stream = [\"nozzle\"]",
        "no such boundary",
    );
    bad(
        "stream = [\"xmin\"]",
        "stream = [\"xmin\"]\npoints = 4",
        "points",
    );
    bad(
        "stream = [\"xmin\"]",
        "stream = [\"xmin\"]\nambient = \"xmax\"",
        "constant temperature",
    );
    bad(
        "stream = [\"xmin\"]",
        "stream = [\"xmin\", \"cold\"]",
        "same gas",
    );
    bad(
        "temperature = 363.15\n[boundary.xmin.species]\nmass_fractions = { H2O = 0.40, O2 = 0.1399, N2 = 0.4601 }",
        "temperature = 268.15\n[boundary.xmin.species]\nmass_fractions = { H2O = 0.002, O2 = 0.2325, N2 = 0.7655 }",
        "same temperature and water",
    );
    bad(
        "stream = [\"xmin\"]",
        "stream = [\"xmin\"]\ninitial = 2.0",
        "initial",
    );
    // with the coflow named as stream 0 it reads
    let t = PDF_DUCT.replace(
        "stream = [\"xmin\"]",
        "stream = [\"xmin\"]\nambient = \"cold\"",
    );
    FlowCase::from_toml(&t, &dir()).unwrap();
}

/// The fog box of the first test with a hot black wall (C9, D497): the fog
/// droplets join the radiation (the gas itself is transparent), absorb and
/// scatter; with `[fog.optics] radiation = false` the gas takes no part.
fn radiating_box(couple: bool) -> String {
    let mut t = BOX.replacen(
        "[boundary.xmin.energy]\nheat_flux = 0.0",
        "[boundary.xmin.energy]\ntemperature = 400.0",
        1,
    );
    t.push_str(&format!(
        r#"
[fog.optics]
radiation = {couple}

[radiation]
regions = ["fluid"]
bundles = 20000
interval = 20
emissivity = {{ xmin = 1.0, xmax = 1.0, ymin = 1.0, ymax = 1.0 }}
"#
    ));
    t
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn fog_droplets_absorb_and_scatter_thermal_radiation() {
    let run_box = |couple: bool| {
        let case = FlowCase::from_toml(&radiating_box(couple), &dir()).unwrap();
        let o = out(&format!("radiating_{couple}"));
        run(&case, "fog_radiation", &o, |_| {}).unwrap()
    };
    let on = run_box(true);
    let rad = on.solves[0]
        .radiation
        .as_ref()
        .expect("a radiation summary");
    let fog = rad.fog.as_ref().expect("the fog in the radiation");
    eprintln!("{fog:?}, gas net {} W", rad.gas);
    assert!(rad.ledger_closed);
    assert_eq!(fog.model, "mie");
    assert!(
        fog.absorption_max > 0.0 && fog.scattering_max > 0.0,
        "{fog:?}"
    );
    assert!(fog.emitted > 0.0);
    assert!(fog.asymmetry_mean >= 0.0 && fog.asymmetry_mean < 1.0);
    // the hot wall heats the fog by radiation: the gas cells absorb more
    // than they emit
    assert!(rad.gas > 0.0, "net power into the fog {} W", rad.gas);
    let off = run_box(false);
    let rad = off.solves[0].radiation.as_ref().unwrap();
    assert!(rad.fog.is_none());
    assert_eq!(rad.gas, 0.0, "a transparent gas without the fog");
}

/// The scattering fog on a device (GPU plan G5): with the bundles on the
/// device data path the run gives the bits of the run on the CPU threads,
/// the droplets scattering in both.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn fog_scatters_on_the_device_path() {
    use foehncraft_flow::radiation::BundleDevice;
    let run_box = |device: BundleDevice| {
        let mut case = FlowCase::from_toml(&radiating_box(true), &dir()).unwrap();
        case.radiation.as_mut().unwrap().device = device;
        let o = out(&format!("radiating_{device:?}"));
        run(&case, "fog_radiation", &o, |_| {}).unwrap()
    };
    let threads = run_box(BundleDevice::Cpu);
    let device = run_box(BundleDevice::CpuDevicePath);
    let numbers = |r: &foehncraft_flow::case::FlowReport| {
        let mut rad = r.solves[0].radiation.clone().expect("a radiation summary");
        assert!(rad.fog.as_ref().unwrap().scattering_max > 0.0);
        rad.seconds = 0.0;
        rad.share = 0.0;
        let book = rad.device.take();
        (
            serde_json::to_string(&rad).unwrap(),
            serde_json::to_string(&r.solves[0].scalars).unwrap(),
            book,
        )
    };
    let (a, b) = (numbers(&threads), numbers(&device));
    assert_eq!(a.0, b.0);
    assert_eq!(a.1, b.1);
    assert!(a.2.is_none());
    let book = b.2.expect("the book of the device");
    assert_eq!(book.name, "cpu-device-path");
    assert!(book.bundles > 0 && book.launches > 0);
}

#[test]
fn the_reader_refuses_broken_fog_optics() {
    let refused = |text: &str| -> String {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        diag::of_error(&e).code.to_string()
    };
    let with = |optics: &str| {
        BOX.replace(
            "[fog]\nfactor = 1e12",
            &format!("[fog]\nfactor = 1e12\n[fog.optics]\n{optics}"),
        )
    };
    // a table with the geometric limit, a table that is not there, no
    // clear-air visibility
    assert_eq!(
        refused(&with("model = \"geometric\"\ntable = \"x.json\"")),
        "FOG001"
    );
    assert_eq!(refused(&with("table = \"no_such_table.json\"")), "FOG001");
    assert_eq!(refused(&with("clear_visibility = 0.0")), "FOG001");
    assert!(FlowCase::from_toml(&with("model = \"geometric\""), &dir()).is_ok());
}

/// A closed box of pure steam at 330 K and three times its saturation
/// pressure in the all-speed form (fog track C10): the mixture holds only
/// `H2O` and the fog liquid, so the vapour pressure is the local pressure
/// of the cell and the droplets grow by conduction at the saturation
/// temperature of their surface. Nucleation sped up by `factor`.
const STEAM_BOX: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.01, 0.01, 0.01]
cells = [3, 3, 1]

[materials.steam]
kind = "gas"
description = "start values of steam as an ideal gas; the mixture replaces c_p, k and mu"
molar_mass = 0.018015
density = { form = "ideal-gas", source = "ideal gas, rho = p M / (R T)" }
specific_heat = 2000.0
conductivity = 0.02
viscosity = 1.1e-5

[fluid]
material = "steam"
temperature = 330.0
operating_pressure = 51600.0

[flow]
convection = true

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = 330.0
density = "compressible"

[species]
names = ["H2O(L)", "H2O"]
initial = { mass_fractions = { "H2O(L)" = 0.0 } }
properties = "mixture"

[fog]
nucleation = "classical"
factor = 1e10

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

[time]
scheme = "bdf1"
time_step = 2e-6
end_time = 4e-4

[solver]
tolerance = 1e-10
max_iterations = 100
outer_iterations = 10
outer_tolerance = 1e-10

[verification]
require_convergence = false
"#;

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn supersaturated_steam_condenses_to_saturation_in_the_all_speed_form() {
    let case = FlowCase::from_toml(STEAM_BOX, &dir()).unwrap();
    let o = out("steam_box");
    let rep = run(&case, "fog_steam_box", &o, |_| {}).unwrap();
    let s = &rep.solves[0];
    // (of the run: the box comes to rest, and its last step has nothing
    // left to scale an error with)
    let f = &s.balance.as_ref().unwrap().first_law_run[0];
    assert!(
        f.relative.abs() < 1e-6,
        "first law of the run {}",
        f.relative
    );
    let (head, rows) = fog_rows(&o);
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let last = rows.last().unwrap();
    let (liquid, number, smax) = (
        last[col("liquid_kg")],
        last[col("number")],
        last[col("max_saturation")],
    );
    // the box holds 3.4e-7 kg of steam (ρ 0.339 kg/m³ in 1e-6 m³); the
    // latent heat of the condensate lifts the steam to its saturation
    // temperature: c_p ΔT/L ≈ 2000 · 23/2.36e6 ≈ 2 % of it condenses (the
    // pressure falls with the vapour, so a little less)
    let gas = 51600.0 * 0.018015 / (8.314_462_618 * 330.0) * 1e-6;
    assert!(
        liquid > 0.008 * gas && liquid < 0.03 * gas,
        "liquid {liquid} kg of {gas} kg"
    );
    assert!(number > 1e6, "droplets {number}");
    // from S = 3 at the start back to the Kelvin equilibrium of its
    // droplets, S = exp(a/r) with a = 2σ/(ρ_l R_v T) ≈ 8.2e-10 m near 350 K
    // and r the radius of the mean droplet (about 3.5 nm with the factor
    // 1e10 on the rate: S ≈ 1.26, not 1)
    assert!(rows[0][col("max_saturation")] > 2.9, "{:?}", rows[0]);
    let r = (3.0 * liquid / (4.0 * std::f64::consts::PI * 980.0 * number)).cbrt();
    let s_eq = (8.2e-10 / r).exp();
    assert!(
        smax > 0.9 * s_eq && smax < 1.1 * s_eq,
        "saturation ratio {smax}, Kelvin equilibrium {s_eq} at r = {r} m"
    );
    // the run's whole first law (J), the latent heat in its row
    let md = std::fs::read_to_string(o.join("flow.md")).unwrap();
    let rel: f64 = md
        .lines()
        .find(|l| l.starts_with("| relative (-) |"))
        .unwrap()
        .split('|')
        .nth(2)
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    assert!(rel.abs() < 1e-5, "first law of the run {rel}");
}

#[test]
fn the_all_speed_form_takes_the_fog_but_not_its_handover() {
    assert!(FlowCase::from_toml(STEAM_BOX, &dir()).is_ok());
    let e = FlowCase::from_toml(
        &STEAM_BOX.replace("factor = 1e10", "factor = 1e10\nhandover_radius = 1e-5"),
        &dir(),
    )
    .expect_err("a handover in the all-speed form was accepted");
    assert!(format!("{e:#}").contains("handover"), "{e:#}");
}

/// A closed box 2 cm wide and 10 cm high of saturated air at 300 K with
/// 1 g of fog per kg of gas (C8, D513): `sizes` of the droplets, `tables`
/// the tables of `[fog]`, `ny` cells over the height, `more` further
/// tables. The mass of the closed volume follows the fog its walls take.
fn fog_box(sizes: &str, tables: &str, ny: usize, more: &str, scheme: &str, t: [f64; 2]) -> String {
    let wall = |b: &str| {
        format!("[boundary.{b}]\ntype = \"wall\"\n[boundary.{b}.energy]\nheat_flux = 0.0\n")
    };
    let walls: String = ["xmin", "xmax", "ymin", "ymax"].map(wall).concat();
    format!(
        r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [0.02, 0.1, 0.01]
cells = [2, {ny}, 1]

[materials.gas]
kind = "gas"
molar_mass = 0.0289647
density = {{ form = "ideal-gas", source = "ideal gas" }}
specific_heat = 1005.0
conductivity = 0.0263
viscosity = 1.8e-5

[fluid]
material = "gas"
temperature = 300.0
operating_pressure = 101325.0
pressure_values = "gauge"

[initial]
velocity = [0.0, 0.0, 0.0]

[energy]
initial = 300.0
density = "variable"
thermodynamic_pressure = "closed-volume"

[species]
names = ["H2O", "H2O(L)", "O2", "N2"]
initial = {{ mass_fractions = {{ H2O = 0.022062, "H2O(L)" = 0.001, O2 = 0.227626, N2 = 0.749312 }} }}
properties = "mixture"

[fog]
nucleation = "none"
initial = {sizes}
{tables}
{more}
{walls}
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[time]
scheme = "{scheme}"
time_step = {}
end_time = {}

[solver]
tolerance = 1e-8
max_iterations = 100
outer_iterations = 20
outer_tolerance = 1e-10

[verification]
require_convergence = false
"#,
        t[0], t[1]
    )
}

const GRAVITY: &str = "[gravity]\nvector = [0.0, -9.81, 0.0]\n";

/// The rows of a csv history: its column names and its numbers.
fn history(path: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head = lines
        .next()
        .unwrap()
        .split(',')
        .map(str::to_string)
        .collect();
    let rows = lines
        .map(|l| {
            l.split(',')
                .map(|v| v.parse().unwrap_or(f64::NAN))
                .collect()
        })
        .collect();
    (head, rows)
}

/// The gas of [`fog_box`] at the start as the merging and falling droplets
/// see it.
fn box_gas(case: &FlowCase, g: f64, factor: f64) -> foehncraft_kernels::coagulation::CoagInput {
    use foehncraft_kernels::species as ks;
    let r = foehncraft_flow::species::Resolved::of(case.species.as_ref().unwrap()).unwrap();
    // the order of the names: the closure N2 last
    let y = [0.022062, 0.001, 0.227626, 0.749312];
    let mix = ks::mixture(&r.data, &y, 300.0);
    // the gas constant of the mixture with its liquid (which has no moles)
    let rho = 101_325.0 * mix.molar_mass / (ks::R * 300.0);
    foehncraft_kernels::coagulation::CoagInput {
        t: 300.0,
        mu: mix.viscosity,
        rho_g: rho,
        rho_l: 998.0,
        lambda: mix.viscosity / 101_325.0
            * (std::f64::consts::PI * ks::R * 300.0 / (2.0 * mix.molar_mass)).sqrt(),
        g,
        eps: 0.0,
        brownian: true,
        factor,
    }
}

/// Droplets of one size settle in still gas (C8): the floor takes ρ Y_l V A
/// per second until the last of the clear layer that grows from the ceiling
/// reaches it, the other walls take none, and the water, the mass and the
/// energy of the closed box are kept.
fn check_settling(scheme: &str) {
    let text = fog_box(
        "{ median_radius = 1e-5 }",
        "[fog.drift]",
        40,
        GRAVITY,
        scheme,
        [0.02, 2.0],
    );
    let case = FlowCase::from_toml(&text, &dir()).unwrap();
    let gas = box_gas(&case, 9.81, 1.0);
    let v = foehncraft_kernels::coagulation::fall_speed(&gas, 1e-5);
    assert!(v > 0.0115 && v < 0.0125, "fall speed {v}");
    let o = out(&format!("fog_settling_{scheme}"));
    let rep = run(&case, "fog_settling", &o, |_| {}).unwrap();
    let expected = gas.rho_g * 1e-3 * v * 2e-4 * 2.0;
    let text = std::fs::read_to_string(o.join("fog_deposition.csv")).unwrap();
    let kg = |b: &str| -> f64 {
        let l = text.lines().find(|l| l.starts_with(b)).unwrap();
        l.split(',').nth(2).unwrap().parse().unwrap()
    };
    let floor = kg("ymin");
    eprintln!("{scheme}: floor {floor:e} kg, exact {expected:e} kg");
    assert!(
        (floor / expected - 1.0).abs() < 3e-3,
        "{floor:e} {expected:e}"
    );
    for b in ["xmin", "xmax", "ymax"] {
        assert_eq!(kg(b), 0.0, "{b}");
    }
    // the water of the gas falls by what the floor took
    let (head, rows) = history(&o.join("fog.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (w, d) = (col("water_kg"), col("deposited_kg_s"));
    let taken: f64 = rows[..rows.len() - 1].iter().map(|r| r[d] * 0.02).sum();
    // (what the time scheme stores: BDF2 sums to (3 Mₙ − Mₙ₋₁)/2 at the
    // end and (M₁ + M₀)/2 at the start, after its first step with BDF1)
    let n = rows.len();
    let lost = if scheme == "bdf2" {
        0.5 * (rows[0][w] + rows[1][w]) - (1.5 * rows[n - 1][w] - 0.5 * rows[n - 2][w])
    } else {
        rows[0][w] - rows[n - 1][w]
    };
    assert!(
        (lost / taken - 1.0).abs() < 1e-6,
        "lost {lost:e}, taken {taken:e}"
    );
    assert_eq!(
        rows.iter().map(|r| r[col("limited_cells")]).sum::<f64>(),
        0.0
    );
    // the accounts of the run
    let bal = rep.solves[0].balance.as_ref().unwrap();
    let ledger = &bal.run.as_ref().unwrap().ledger;
    let mass = ledger.iter().find(|a| a.quantity == "mass").unwrap();
    // the change of the mass that the time scheme makes of the losses L_n:
    // −Σ Lₙ Δt with BDF1; with BDF2 (after a first step with BDF1) each
    // change follows from 3 ΔMₙ = ΔMₙ₋₁ − 2 Lₙ Δt
    let (mut change, mut last) = (0.0, 0.0);
    for (k, r) in rows.iter().enumerate() {
        let loss = r[d] * 0.02;
        last = if scheme == "bdf2" && k > 0 {
            (last - 2.0 * loss) / 3.0
        } else {
            -loss
        };
        change += last;
    }
    eprintln!(
        "{scheme}: mass {:e} kg, expected {change:e} kg",
        mass.storage
    );
    assert!(
        (mass.storage / change - 1.0).abs() < 1e-8,
        "mass {:e} {change:e}",
        mass.storage
    );
    let f = &bal.first_law_run[0];
    assert!(f.relative.abs() < 1e-7, "first law {:e}", f.relative);
    assert!(
        f.rows
            .iter()
            .any(|r| r.name == names::FOG_DEPOSITION_ENTHALPY),
        "{f:#?}"
    );
    let _ = std::fs::remove_dir_all(&o);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_settling_fog_reaches_the_floor_at_its_fall_speed_bdf1() {
    check_settling("bdf1");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_settling_fog_reaches_the_floor_at_its_fall_speed_bdf2() {
    check_settling("bdf2");
}

/// Droplets of one size merge by Brownian motion (C8, sped up by `factor`):
/// the number follows the moment equations integrated on their own with
/// small steps, the liquid stays.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only")]
fn a_merging_fog_loses_droplets_and_keeps_its_liquid() {
    use foehncraft_kernels::{coagulation as cg, nucleation as nk};
    let text = fog_box(
        "{ median_radius = 5e-6 }",
        "[fog.coagulation]\nfactor = 1e5",
        2,
        "",
        "bdf1",
        [0.5, 20.0],
    );
    let case = FlowCase::from_toml(&text, &dir()).unwrap();
    let gas = box_gas(&case, 0.0, 1e5);
    let r = 5e-6_f64;
    let n0 = gas.rho_g * 1e-3 / (4.0 / 3.0 * std::f64::consts::PI * 998.0 * r.powi(3));
    let mut m: Vec<f64> = (0..4).map(|k| n0 * r.powi(k)).collect();
    // (to the start of the last step, whose row the history ends with)
    let steps = 4000;
    let h = 19.5 / steps as f64;
    for _ in 0..steps {
        let rate = |m: &[f64]| {
            let q = nk::quadrature(m, 2);
            let mut s = vec![0.0; 4];
            cg::sources(&q, &cg::node_kernels(&gas, &q), &mut s);
            s
        };
        let half: Vec<f64> = m
            .iter()
            .zip(rate(&m))
            .map(|(m, s)| m + 0.5 * h * s)
            .collect();
        m = m.iter().zip(rate(&half)).map(|(m, s)| m + h * s).collect();
    }
    let o = out("fog_merging");
    run(&case, "fog_merging", &o, |_| {}).unwrap();
    let (head, rows) = history(&o.join("fog.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let last = &rows[rows.len() - 1];
    let volume = 2e-5;
    let (n, exact) = (last[col("number")] / volume, m[0]);
    eprintln!("merging: {n:e} droplets per m3, exact {exact:e}, start {n0:e}");
    assert!(
        exact < 0.5 * n0,
        "the droplets hardly merged: {exact:e} of {n0:e}"
    );
    assert!((n / exact - 1.0).abs() < 0.01, "{n:e} {exact:e}");
    let l = col("liquid_kg");
    assert!(
        (last[l] / rows[0][l] - 1.0).abs() < 5e-3,
        "{} {}",
        last[l],
        rows[0][l]
    );
    let _ = std::fs::remove_dir_all(&o);
}

#[test]
fn the_reader_checks_the_drift_the_merging_and_the_given_sizes() {
    let refused = |text: &str| -> String {
        let e = FlowCase::from_toml(text, &dir()).expect_err("the case was accepted");
        assert_eq!(diag::of_error(&e).code.to_string(), "FOG001", "{e:#}");
        format!("{e:#}")
    };
    let of = |sizes: &str, tables: &str, more: &str| {
        fog_box(sizes, tables, 4, more, "bdf1", [0.02, 0.1])
    };
    let one = "{ median_radius = 1e-5 }";
    let ok = of(one, "[fog.drift]\n[fog.coagulation]", GRAVITY);
    assert!(FlowCase::from_toml(&ok, &dir()).is_ok());
    // nothing moves the droplets, nothing makes them meet
    assert!(refused(&of(one, "[fog.drift]", "")).contains("[gravity]"));
    let m = refused(&of(one, "[fog.coagulation]\nbrownian = false", ""));
    assert!(m.contains("meet"), "{m}");
    // a closed box of constant density has no room for a mass sink
    let fixed = ok
        .replace("density = \"variable\"\n", "")
        .replace("thermodynamic_pressure = \"closed-volume\"\n", "");
    assert!(refused(&fixed).contains("closed-volume"));
    let none = fixed.replace("[fog.drift]", "[fog.drift]\ndeposition = \"none\"");
    assert!(FlowCase::from_toml(&none, &dir()).is_ok());
    // sizes in metres, of a gas that has fog
    assert!(refused(&of("{ median_radius = 5.0 }", "", "")).contains("metres"));
    let dry = of(one, "", "")
        .replace("\"H2O(L)\" = 0.001, ", "")
        .replace("0.749312", "0.750312");
    assert!(refused(&dry).contains("fog liquid"));
}
