//! Periodic conjugate heat transfer (D109 (1), D112, D194): periodic pairs
//! through solid regions, the heat-flux mode of the energy equation with a
//! bulk temperature, and a mass-flow drive per fluid part.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::scalar::ScalarSummary;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "foehncraft_cht_periodic_{name}_{}",
        std::process::id()
    ))
}

fn run_case(text: &str, name: &str) -> FlowReport {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = out(name);
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn refused(text: &str) -> (String, String) {
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, "refused", &out("refused"), |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    (diag::of_error(&e).code.to_string(), format!("{e:#}"))
}

fn temperature(r: &FlowReport) -> &ScalarSummary {
    r.solves[0]
        .scalars
        .iter()
        .find(|s| s.name == "temperature")
        .unwrap()
}

/// Two concentric pipes with an air gap at rest on an axisymmetric wedge:
/// three fluids (two driven with their own heat-flux pairs, the gap a
/// closed periodic region) and three solids. The radial heat flow is the
/// one of the series of the developed laminar resistances, Nu = 48/11 in
/// the pipe and 5.7776 on the heated inner wall of the annulus: 28.73 W/m.
#[test]
fn concentric_pipes_pass_the_series_heat_flow() {
    let r = run_case(
        &text("cht_concentric_pipes_periodic.toml"),
        "concentric_pipes",
    );
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.solves[0].converged);
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    // per metre of pipe: the 5° wedge of a 20 mm module
    let per_metre = 360.0 / 5.0 / 0.02;
    let q = b("interface-gap-inner_tube").heat_flow.unwrap() * per_metre;
    assert!((q - 28.73).abs() < 0.01 * 28.73, "q' = {q} W/m");
    // the same heat through every layer, none into the insulation
    for n in [
        "interface-inner_tube",
        "interface-gap-outer_tube",
        "interface-oil-outer_tube",
    ] {
        let h = b(n).heat_flow.unwrap().abs() * per_metre;
        assert!((h - q).abs() < 1e-3 * q, "{n}: {h} W/m");
    }
    assert!(b("interface-oil-shell").heat_flow.unwrap().abs() * per_metre < 1e-5 * q);
    // the given bulk temperatures
    assert!((b("xmin").mixed_mean.unwrap() - 360.0).abs() < 1e-9);
    assert!((b("oil_a").mixed_mean.unwrap() - 300.0).abs() < 1e-9);
    // the ledger: the five interfaces are internal pairs that cancel, the
    // two streams of the heat-flux pairs bring and take the heat, and the
    // work of the two drives (each on its own fluid part) is booked, so
    // the kinetic energy closes without a negative numerical dissipation
    let bal = &r.solves[0].balance.as_ref().unwrap().last;
    let th = bal
        .ledger
        .iter()
        .find(|a| a.quantity == "thermal energy")
        .unwrap();
    assert!(th.relative.abs() < 1e-9, "{th:?}");
    let pairs: Vec<_> = bal.pairs.iter().filter(|p| p.pair >= 3001).collect();
    assert_eq!(pairs.len(), 5, "{:?}", bal.pairs);
    assert!(pairs.iter().all(|p| p.residual == 0.0));
    let stream = |n: &str| {
        th.terms
            .iter()
            .find(|t| t.boundary.as_deref() == Some(n))
            .unwrap()
            .value
    };
    let (w, o) = (stream("xmin–xmax"), stream("oil_a–oil_b"));
    assert!(w > 0.0 && o < 0.0, "{w} {o}");
    assert!(
        (w * per_metre - q).abs() < 1e-3 * q,
        "{} W/m",
        w * per_metre
    );
    let ke = &bal.kinetic_energy;
    assert!(ke.body_force > 0.0, "{ke:?}");
    assert!(
        ke.numerical_dissipation >= -1e-9 * ke.viscous_dissipation,
        "{ke:?}"
    );
    assert!(
        r.warnings
            .iter()
            .all(|w| w.code != "BAL003" && w.code != "BAL004"),
        "{:?}",
        r.warnings
    );
    // the first-law summary: the domain and the six regions; the stream
    // of the water pair in, that of the oil pair out, the drives as work
    let fl = &r.solves[0].balance.as_ref().unwrap().first_law;
    assert_eq!(fl.len(), 7, "{fl:?}");
    assert!(fl[0].relative.abs() < 1e-9, "{:?}", fl[0]);
    assert!((fl[0].e_in - w).abs() <= 1e-12 * w, "{:?}", fl[0]);
    assert!(fl[0].e_work > 0.0, "{:?}", fl[0]);
    for f in &fl[1..] {
        assert!(f.relative.abs() < 5e-3, "{f:?}");
    }
}

/// A laminar channel between two conducting slabs, heated from outside,
/// one pair across the fluid and both slabs: Nu = 140/17 of the uniformly
/// heated channel, the slabs conduct the flux straight through, the jump
/// carries out the heat of the walls and the bulk temperature is the
/// given one.
#[test]
fn walled_channel_takes_the_developed_nusselt_number() {
    let r = run_case(&text("cht_channel_walls_periodic.toml"), "walls");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.solves[0].converged);
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    // the bulk temperatures: 300 K at xmin, Δ = 0.4 W / 100 W/K higher at xmax
    let (ta, tb) = (b("xmin").mixed_mean.unwrap(), b("xmax").mixed_mean.unwrap());
    assert!((ta - 300.0).abs() < 1e-9, "{ta}");
    assert!((tb - ta - 4e-3).abs() < 1e-6, "{tb} {ta}");
    // Nu with the interface temperature at xmin (the module mean less Δ/2)
    let tw = b("interface-lower").mean - 2e-3;
    let nu = 2.0 * 1.0 / (1.0 * (tw - ta));
    assert!((nu / (140.0 / 17.0) - 1.0).abs() < 0.01, "Nu = {nu}");
    // the slab: q t / k = 20 mK
    let ds = b("ymin").mean - b("interface-lower").mean;
    assert!((ds - 0.02).abs() < 2e-4, "{ds}");
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-8, "{e:?}");
    assert!((e.convection + 0.4).abs() < 1e-9, "{e:?}");
}

/// The heat of the walled channel put in other ways: as a volume source
/// in each slab (the interface flux stays uniform, so Nu is the same) and
/// as a heat flux that grows along x with the same total. Q counts both,
/// so the jump and the ledger are those of the plain flux walls.
#[test]
fn sources_and_expression_fluxes_count_in_the_jump() {
    let base = text("cht_channel_walls_periodic.toml");
    let walls = "[boundary.ymin.energy]\nheat_flux = 1.0\n";
    let sources = base
        .replace(walls, "")
        .replace("[boundary.ymax.energy]\nheat_flux = 1.0\n", "")
        .replace(
            "[energy]\ninitial = 300.0\n",
            "[energy]\ninitial = 300.0\n[[energy.sources]]\nregion = \"lower\"\npower = 0.2\n\
             [[energy.sources]]\nregion = \"upper\"\npower_density = 5.0\n",
        );
    assert_ne!(sources, base);
    let ramp = base.replace(
        walls,
        "[boundary.ymin.energy]\nheat_flux = \"0.5 + 0.5*x\"\n",
    );
    assert_ne!(ramp, base);
    for (name, text) in [("sources", sources), ("ramp", ramp)] {
        let r = run_case(&text, name);
        assert!(r.failures.is_empty(), "{name}: {:?}", r.failures);
        assert!(r.solves[0].converged, "{name}");
        let t = temperature(&r);
        let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
        let (ta, tb) = (b("xmin").mixed_mean.unwrap(), b("xmax").mixed_mean.unwrap());
        assert!((ta - 300.0).abs() < 1e-9, "{name}: {ta}");
        assert!((tb - ta - 4e-3).abs() < 1e-6, "{name}: {tb} {ta}");
        let e = t.energy.as_ref().unwrap();
        assert!(e.relative < 1e-8, "{name}: {e:?}");
        if name == "sources" {
            let tw = b("interface-lower").mean - 2e-3;
            let nu = 2.0 / (tw - ta);
            assert!((nu / (140.0 / 17.0) - 1.0).abs() < 0.01, "Nu = {nu}");
        }
    }
}

/// Water and oil on the two sides of a steel plate, each with its own
/// periodic pair, drive and heat-flux mode: each drive gives its own mass
/// flow (the parabolic profile needs 12 μ U / h² of each fluid), and the
/// heat through the plate is the series value U A ΔT_b with the fully
/// developed h = 5.385 k / (2h) of each side.
#[test]
fn two_fluids_take_their_own_drives_and_jumps() {
    let r = run_case(&text("cht_two_fluids_periodic.toml"), "two");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let oil = s.periodic.iter().find(|p| p.from == "oil_a").unwrap();
    let water = s.periodic.iter().find(|p| p.from == "xmin").unwrap();
    assert!((oil.mass_flow / 1.7e-4 - 1.0).abs() < 1e-9);
    assert!((water.mass_flow / 1.9931e-4 - 1.0).abs() < 1e-9);
    let beta_oil = 12.0 * 0.005 * 0.1 / 0.002f64.powi(2);
    assert!(
        (oil.driving_force / beta_oil - 1.0).abs() < 0.05,
        "{}",
        oil.driving_force
    );
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    assert!((b("xmin").mixed_mean.unwrap() - 340.0).abs() < 1e-9);
    assert!((b("oil_a").mixed_mean.unwrap() - 300.0).abs() < 1e-9);
    let q = -b("interface-plate").heat_flow.unwrap();
    // water k at 320 K (the material's curve), the oil and plate constant
    let kw = 0.6368;
    let u = 1.0 / (0.004 / (5.385 * kw) + 0.0005 / 15.0 + 0.004 / (5.385 * 0.13));
    let dtb = 40.0 - 0.5 * (b("oil_b").mixed_mean.unwrap() - 300.0)
        + 0.5 * (b("xmax").mixed_mean.unwrap() - 340.0);
    let q_ref = u * 1e-5 * dtb;
    assert!((q / q_ref - 1.0).abs() < 0.02, "Q = {q}, series {q_ref}");
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-6, "{e:?}");
}

/// The heat-flux mode needs a bulk temperature, a periodic side, and a
/// part whose heat does not follow its level.
#[test]
fn periodic_energy_conditions_are_checked() {
    let base = text("cht_channel_walls_periodic.toml");
    let no_bulk = base.replace(
        "bulk_temperature = 300.0           # K, the bulk temperature at x = 0\n",
        "",
    );
    let (code, msg) = refused(&no_bulk);
    assert_eq!(code, "THM010", "{msg}");
    let wall = base.replace(
        "[boundary.ymin.energy]\nheat_flux = 1.0",
        "[boundary.ymin.energy]\nperiodic = \"heat-flux\"\nbulk_temperature = 300.0",
    );
    let (code, msg) = refused(&wall);
    assert_eq!(code, "THM003", "{msg}");
    let fixed = base.replace(
        "[boundary.ymin.energy]\nheat_flux = 1.0",
        "[boundary.ymin.energy]\ntemperature = 310.0",
    );
    let (code, msg) = refused(&fixed);
    assert_eq!(code, "THM010", "{msg}");
    assert!(msg.contains("periodic pairs of their own"), "{msg}");
}

/// The exact radial heat flow per metre of the concentric pipes with a
/// transparent radiating gap (grey walls ε on both sides): conduction and
/// radiation in parallel across the gap, in series with the other
/// resistances of `concentric_pipes_pass_the_series_heat_flow`.
fn concentric_with_radiation(eps: f64) -> f64 {
    use std::f64::consts::PI;
    let sigma = 5.670_374_419e-8;
    let (kw, ks, ka, ko) = (0.65, 15.0, 0.028, 0.13);
    let rw = 1.0 / (PI * kw * 48.0 / 11.0);
    let rs1 = (11.0f64 / 10.0).ln() / (2.0 * PI * ks);
    let ra = (15.0f64 / 11.0).ln() / (2.0 * PI * ka);
    let rs2 = (16.0f64 / 15.0).ln() / (2.0 * PI * ks);
    let ro = 0.016 / (2.0 * PI * 0.016 * ko * 5.7776);
    let (r1, r2) = (0.011, 0.015);
    let f = |q: f64| {
        let t1 = 360.0 - q * (rw + rs1);
        let t2 = 300.0 + q * (rs2 + ro);
        (t1 - t2) / ra
            + 2.0 * PI * r1 * sigma * (t1.powi(4) - t2.powi(4))
                / (1.0 / eps + r1 / r2 * (1.0 / eps - 1.0))
            - q
    };
    let (mut lo, mut hi) = (0.0, 100.0);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if f(m) > 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    lo
}

/// The concentric pipes with thermal radiation across the transparent air
/// gap (R1b): the Monte Carlo bundles reflect at the wedge planes and wrap
/// through the gap's periodic pair; the radial heat flow rises from 28.73
/// to the exact 44.23 W/m of conduction and radiation in parallel, every
/// layer carries it, and the radiation the inner tube loses the outer one
/// gains.
#[test]
fn concentric_pipes_with_radiation_across_the_gap() {
    let exact = concentric_with_radiation(0.8);
    assert!((exact - 44.2255).abs() < 1e-3, "{exact}");
    let r = run_case(
        &text("cht_concentric_pipes_radiation_periodic.toml"),
        "concentric_radiation",
    );
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.solves[0].converged);
    let t = temperature(&r);
    let b = |n: &str| t.boundaries.iter().find(|b| b.boundary == n).unwrap();
    let per_metre = 360.0 / 5.0 / 0.02;
    // the water gives the inner tube what crosses the gap
    let q = b("interface-inner_tube").heat_flow.unwrap().abs() * per_metre;
    eprintln!("q' = {q:.4} W/m, exact {exact:.4} W/m");
    assert!(
        (q - exact).abs() < 0.01 * exact,
        "q' = {q} W/m against {exact}"
    );
    let h = b("interface-oil-outer_tube").heat_flow.unwrap().abs() * per_metre;
    assert!((h - q).abs() < 2e-3 * q, "oil side {h} W/m");
    // the radiation part
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    assert!(rad.ledger_closed);
    let w = |n: &str| rad.walls.iter().find(|w| w.name == n).unwrap().net;
    let (inner, outer) = (w("interface-gap-inner_tube"), w("interface-gap-outer_tube"));
    assert!(inner < 0.0 && outer > 0.0, "{inner} {outer}");
    assert!((inner + outer).abs() < 0.01 * outer, "{inner} {outer}");
    // the conduction across the gap is what radiation leaves
    let gap = b("interface-gap-inner_tube").heat_flow.unwrap().abs() * per_metre;
    assert!(
        (gap + outer * per_metre - q).abs() < 0.01 * q,
        "gap conduction {gap} + radiation {} against {q}",
        outer * per_metre
    );
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-3, "{e:?}");
}

/// A grey gas slab (κ L = 1) of negligible conductivity at rest between two
/// black solid walls held at 1000 K and 500 K outside, periodic along x,
/// mirrors in z (R1b): the gas comes to radiative equilibrium through the
/// coupling of its emission to the energy equation, and the heat flux
/// across it is Ψ σ (T₁⁴ − T₂⁴) with the wall surface temperatures and Ψ
/// = 0.55341 of the exact integral equation (Heaslet and Warming 1965,
/// `foehncraft_radiation::exact::slab_equilibrium`).
#[test]
fn participating_gas_slab_reaches_radiative_equilibrium() {
    let case = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.02, 0.12, 0.01]
cells = [2, 24, 1]
zones = [
  { name = "lower", lower = [0.0, 0.0, 0.0], upper = [0.02, 0.01, 0.01] },
  { name = "upper", lower = [0.0, 0.11, 0.0], upper = [0.02, 0.12, 0.01] },
]
[fluid]
material = "grey-gas"
[materials.grey-gas]
kind = "gas"
description = "a grey test gas of negligible conductivity"
density = 0.3
viscosity = 4.0e-5
specific_heat = 1100.0
conductivity = 1.0e-6
absorption_coefficient = 10.0
[materials.black-wall]
kind = "solid"
density = 7900.0
specific_heat = 500.0
conductivity = 50.0
emissivity = 1.0
[regions.lower]
kind = "solid"
zones = ["lower"]
material = "black-wall"
[regions.upper]
kind = "solid"
zones = ["upper"]
material = "black-wall"
[energy]
initial = 750.0
temperature_dependent = false
[radiation]
regions = ["fluid"]
bundles = 100000
interval = 5
average = 10
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
temperature = 1000.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
temperature = 500.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-8
max_iterations = 2000
[solver.energy]
relaxation = 1.0
tolerance = 1e-12
max_iter = 200
[output]
vtkhdf = false
wall_csv = false
"#;
    let r = run_case(case, "equilibrium_slab");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    assert!(rad.ledger_closed);
    let w = |n: &str| rad.walls.iter().find(|w| w.name == n).unwrap();
    let (lo, hi) = (w("interface-lower"), w("interface-upper"));
    let sigma = 5.670_374_419e-8;
    let q = hi.net / hi.area;
    let psi = q / (sigma * (lo.temperature.powi(4) - hi.temperature.powi(4)));
    eprintln!(
        "equilibrium slab: walls {:.2} K, {:.2} K, q {q:.1} W/m², Ψ {psi:.5} (exact 0.55341), \
         gas net {:.3e} W, iterations {}",
        lo.temperature, hi.temperature, rad.gas, r.solves[0].iterations
    );
    assert!((psi - 0.55341).abs() < 0.015 * 0.55341, "Ψ {psi}");
    // what the hot wall loses the cold wall gains, the gas keeps nothing
    assert!(
        (lo.net + hi.net).abs() < 0.01 * hi.net,
        "{} {}",
        lo.net,
        hi.net
    );
    assert!(rad.gas.abs() < 0.01 * hi.net, "gas {}", rad.gas);
}

/// The grey slab of `participating_gas_slab_reaches_radiative_equilibrium`
/// with the conductivity `k` of the gas and extra `[radiation]` keys.
fn slab_case(k: f64, radiation: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.02, 0.12, 0.01]
cells = [2, 24, 1]
zones = [
  {{ name = "lower", lower = [0.0, 0.0, 0.0], upper = [0.02, 0.01, 0.01] }},
  {{ name = "upper", lower = [0.0, 0.11, 0.0], upper = [0.02, 0.12, 0.01] }},
]
[fluid]
material = "grey-gas"
[materials.grey-gas]
kind = "gas"
description = "a grey test gas"
density = 0.3
viscosity = 4.0e-5
specific_heat = 1100.0
conductivity = {k}
absorption_coefficient = 10.0
[materials.black-wall]
kind = "solid"
density = 7900.0
specific_heat = 500.0
conductivity = 50.0
emissivity = 1.0
[regions.lower]
kind = "solid"
zones = ["lower"]
material = "black-wall"
[regions.upper]
kind = "solid"
zones = ["upper"]
material = "black-wall"
[energy]
initial = 750.0
temperature_dependent = false
[radiation]
regions = ["fluid"]
{radiation}
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymin.energy]
temperature = 1000.0
[boundary.ymax]
type = "wall"
[boundary.ymax.energy]
temperature = 500.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-8
max_iterations = 2000
[solver.energy]
relaxation = 1.0
tolerance = 1e-12
max_iter = 200
[output]
vtkhdf = false
wall_csv = false
"#
    )
}

/// The grey slab (κ L = 1) with conduction and radiation (RA1, the problem
/// of Viskanta and Grosh 1962): a gas of conduction–radiation number N =
/// kκ/(4σT₁³) = 0.1 between black walls. The heat flux across it, and its
/// radiative part at the hot wall, match the exact solution of the
/// one-dimensional problem with the wall surface temperatures of the run
/// (`foehncraft_radiation::exact::slab_conduction_radiation`, 400 layers).
/// The run uses the cost control of RA1: the bundles of each call from a
/// target error of the running mean, the calls from the change of the
/// emission; the ledger books the power the radiation takes into the
/// fixed-temperature walls behind the solids (none: they are behind
/// solids) and closes.
#[test]
fn slab_with_conduction_and_radiation_matches_the_exact_solution() {
    let sigma = 5.670_374_419e-8;
    // N = 0.1 at T₁ = 1000 K: k = 0.4 σ T₁³ / κ
    let k = 0.4 * sigma * 1e9 / 10.0;
    let case = slab_case(
        k,
        "bundles = 20000\nerror = 0.005\nmin_bundles = 5000\nmax_bundles = 400000\n\
         interval = 5\nmax_interval = 100\naverage = 10",
    );
    let r = run_case(&case, "conduction_radiation_slab");
    let rad = r.solves[0].radiation.as_ref().expect("a radiation summary");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(rad.ledger_closed);
    let w = |n: &str| rad.walls.iter().find(|w| w.name == n).unwrap();
    let (lo, hi) = (w("interface-lower"), w("interface-upper"));
    let (t1, t2) = (lo.temperature, hi.temperature);
    let n_cr = k * 10.0 / (4.0 * sigma * t1.powi(3));
    let ex = foehncraft_radiation::exact::slab_conduction_radiation(1.0, n_cr, t2 / t1, 400);
    let s1 = sigma * t1.powi(4);
    let t = temperature(&r);
    let top = t.boundaries.iter().find(|b| b.boundary == "ymax").unwrap();
    // the heat flux leaves through the cold boundary (flux into the domain)
    let q = -top.flux;
    let q_rad = -lo.net / lo.area;
    eprintln!(
        "conduction-radiation slab: walls {t1:.2} K, {t2:.2} K, N {n_cr:.4}, q {q:.1} \
         (exact {:.1}) W/m², radiative at the hot wall {q_rad:.1} (exact {:.1}); calls {}, \
         bundles {} total {}, last interval {}, mean error {:.2e}, iterations {}",
        ex.flux * s1,
        ex.radiative_hot * s1,
        rad.calls,
        rad.bundles,
        rad.bundles_total,
        rad.interval,
        rad.mean_error,
        r.solves[0].iterations
    );
    assert!((q - ex.flux * s1).abs() < 0.01 * ex.flux * s1, "q {q}");
    assert!(
        (q_rad - ex.radiative_hot * s1).abs() < 0.02 * ex.radiative_hot * s1,
        "radiative {q_rad}"
    );
    // the controller: the mean reached its target, the bundles stayed in
    // their bounds and the calls spread out once the temperatures settled
    assert!(rad.mean_error < 0.0075, "mean error {}", rad.mean_error);
    // the bundles of a call are shared among the emitters in whole numbers, so
    // a call at the floor of `min_bundles` may carry a few bundles fewer
    assert!((4950..=400_000).contains(&rad.bundles), "{}", rad.bundles);
    assert!(rad.interval > 5, "last interval {}", rad.interval);
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative < 1e-3, "{e:?}");
}

/// RA2: a WSGG table of one grey gas with weight one is the grey gas of the
/// same κ (here κ = K p_a = 50 · 0.2 = 10 1/m): the coupled slab with
/// conduction and radiation gives the grey result within the noise, the run
/// record names the coefficients, and κ of a material is refused beside it.
#[test]
fn wsgg_of_one_grey_gas_is_the_grey_gas() {
    let sigma = foehncraft_radiation::SIGMA;
    let k = 0.4 * sigma * 1e9 / 10.0;
    let keys = "bundles = 20000\nerror = 0.005\nmin_bundles = 5000\nmax_bundles = 400000\n\
                interval = 5\nmax_interval = 100\naverage = 10";
    let gas = "[radiation.gas]\nmodel = \"wsgg\"\ncoefficients = \"table\"\nx_h2o = 0.1\n\
               x_co2 = 0.1\nk = [50.0]\nb = [[1.0]]";
    let grey = run_case(&slab_case(k, keys), "wsgg_grey_reference");
    let case = slab_case(k, &format!("{keys}\n{gas}"));
    let refused_text = case.clone();
    let case = case.replace("absorption_coefficient = 10.0\n", "");
    let r = run_case(&case, "wsgg_one_gas");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let flux = |r: &FlowReport| {
        -temperature(r)
            .boundaries
            .iter()
            .find(|b| b.boundary == "ymax")
            .unwrap()
            .flux
    };
    let (q, q0) = (flux(&r), flux(&grey));
    let rad = r.solves[0].radiation.as_ref().unwrap();
    eprintln!(
        "WSGG of one gas: q {q:.1} W/m², grey {q0:.1} W/m²; {:?}",
        rad.spectral
    );
    assert!(rad.ledger_closed);
    assert!((q / q0 - 1.0).abs() < 0.01, "{q} against {q0}");
    let sp = rad.spectral.as_ref().expect("the WSGG record");
    assert_eq!((sp.coefficients.as_str(), sp.gases), ("table", 1));
    assert!((sp.absorption[0] - 10.0).abs() < 1e-12 && (sp.ratio - 1.0).abs() < 1e-15);
    let (code, msg) = refused(&refused_text);
    assert!(
        code.starts_with("RAD") && msg.contains("absorption_coefficient"),
        "{code}: {msg}"
    );
}

/// A look-up table whose g points all have κ = 10 1/m and whose shares sum
/// to one at every temperature: the grey gas of κ = 10 1/m written as an
/// FSCK or SLW table (RA4). `nodes` g points of equal weight, the H2O and
/// CO2 axes around x = 0.1.
fn grey_table(model: &str, nodes: usize, pressure: f64) -> String {
    use foehncraft_radiation::kdist_table::{FORMAT, KdistTable};
    let g: Vec<f64> = (0..nodes)
        .map(|i| (i as f64 + 0.5) / nodes as f64)
        .collect();
    let t = KdistTable {
        format: FORMAT.into(),
        model: model.into(),
        provenance: "grey test table".into(),
        pressure,
        t0: 1000.0,
        reference_temperature: 1000.0,
        reference_fractions: vec![0.1, 0.1],
        g,
        w: vec![1.0 / nodes as f64; nodes],
        cross_sections: Vec::new(),
        temperatures: vec![200.0, 3000.0],
        species: vec!["H2O".into(), "CO2".into()],
        fractions: vec![vec![0.05, 0.2], vec![0.05, 0.2]],
        k: vec![10.0; 2 * 2 * 2 * nodes],
        a: vec![1.0; 2 * nodes],
        band_fraction: vec![1.0, 1.0],
    };
    t.check().unwrap();
    t.to_json().unwrap()
}

/// RA4: an FSCK table (2 g points) and an SLW table (3 grey gases) of the
/// grey gas κ = 10 1/m give the coupled slab with conduction and radiation
/// of the grey gas within the noise; the record names the table; a table of
/// the other model, of another pressure, or κ of a material beside it are
/// refused.
#[test]
fn fsck_and_slw_tables_of_one_grey_gas_are_the_grey_gas() {
    let sigma = foehncraft_radiation::SIGMA;
    let k = 0.4 * sigma * 1e9 / 10.0;
    let keys = "bundles = 20000\nerror = 0.005\nmin_bundles = 5000\nmax_bundles = 400000\n\
                interval = 5\nmax_interval = 100\naverage = 10";
    let dir = out("kdist_tables");
    std::fs::create_dir_all(&dir).unwrap();
    let write = |name: &str, text: String| -> String {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        p.to_string_lossy().replace('\\', "/")
    };
    let fsck = write("fsck.json", grey_table("fsck", 2, 101_325.0));
    let slw = write("slw.json", grey_table("slw", 3, 101_325.0));
    let high = write("high.json", grey_table("fsck", 2, 2.0e5));
    let gas = |model: &str, table: &str| {
        format!(
            "[radiation.gas]\nmodel = \"{model}\"\ntable = \"{table}\"\nx_h2o = 0.1\nx_co2 = 0.1"
        )
    };
    let grey = run_case(&slab_case(k, keys), "kdist_grey_reference");
    let flux = |r: &FlowReport| {
        -temperature(r)
            .boundaries
            .iter()
            .find(|b| b.boundary == "ymax")
            .unwrap()
            .flux
    };
    let q0 = flux(&grey);
    for (model, table, nodes) in [("fsck", &fsck, 2), ("slw", &slw, 3)] {
        let case = slab_case(k, &format!("{keys}\n{}", gas(model, table)))
            .replace("absorption_coefficient = 10.0\n", "");
        let r = run_case(&case, &format!("kdist_{model}"));
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        let rad = r.solves[0].radiation.as_ref().unwrap();
        let q = flux(&r);
        eprintln!(
            "{model} table of one grey gas: q {q:.1} W/m², grey {q0:.1} W/m²; {:?}",
            rad.spectral
        );
        assert!(rad.ledger_closed);
        assert!((q / q0 - 1.0).abs() < 0.01, "{model}: {q} against {q0}");
        let sp = rad.spectral.as_ref().expect("the table record");
        assert_eq!((sp.model.as_str(), sp.gases), (model, nodes));
        assert!(sp.coefficients.ends_with(".json"), "{}", sp.coefficients);
        assert!(
            sp.source.contains("clamped to the table so far: 0"),
            "{}",
            sp.source
        );
    }
    let base = slab_case(k, &format!("{keys}\n{}", gas("fsck", &fsck)));
    for (text, want) in [
        (base.clone(), "absorption_coefficient"),
        (
            slab_case(k, &format!("{keys}\n{}", gas("slw", &fsck)))
                .replace("absorption_coefficient = 10.0\n", ""),
            "fsck table",
        ),
        (
            slab_case(k, &format!("{keys}\n{}", gas("fsck", &high)))
                .replace("absorption_coefficient = 10.0\n", ""),
            "one pressure",
        ),
        (
            slab_case(k, &format!("{keys}\n{}", gas("fsck", "missing.json")))
                .replace("absorption_coefficient = 10.0\n", ""),
            "missing.json",
        ),
    ] {
        let (code, msg) = refused(&text);
        assert!(
            code.starts_with("RAD") && msg.contains(want),
            "{code}: {msg}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
