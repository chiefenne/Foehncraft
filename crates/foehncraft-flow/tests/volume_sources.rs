//! Generic conservative volume sources, `[[sources]]` (step 35, BFB-4a):
//! a duct whose gas takes hot mass and heat from volume sources leaves at
//! the temperature of the heat balance Σ ṁ h_s(T) with h_s = ∫ c_p dT; a
//! mixture with a sink, a fan and a cooler keeps its species, elements and
//! scalars to round-off and mixes them as the mass flows say; a plug flow
//! takes the momentum of a jet, a fan and a screen as its boundaries'
//! momentum balance says; a source next to a turbulent inlet has its
//! back-diffusion through the inlet booked, or stopped by `convective_only`
//! (the Danckwerts inlet of the species); a transient
//! source that ramps up closes its mass in every step; and the reader
//! names what it refuses (SRC001 to SRC004).

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use std::path::Path;

/// The duct: 2 m × 0.2 m, adiabatic walls, air at 300 K through a
/// mass-flow inlet; c_p = 950 + 0.2 T, so h_s(T) = 950 T + 0.1 T² up to a
/// constant.
const DUCT: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 0.2, 0.1]
cells = [80, 10, 1]

[materials.gas]
kind = "gas"
description = "an ideal gas with the molar mass of air and c_p linear in T"
molar_mass = 0.0289647
density = { form = "ideal-gas", source = "ideal gas, rho = p M / (R T)" }
specific_heat = "950 + 0.2*T"
conductivity = 0.03
viscosity = 5e-5

[fluid]
material = "gas"
temperature = 300.0
operating_pressure = 101325.0
pressure_values = "gauge"

[energy]
initial = 300.0
density = "variable"
mixture_enthalpy_start = 20

[initial]
velocity = [0.2, 0.0, 0.0]

[boundary.xmin]
type = "mass-flow-inlet"
mass_flow = 0.005
[boundary.xmin.energy]
temperature = 300.0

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

[solver]
tolerance = 1e-9
max_iterations = 1500
log_every = 500

[solver.scalar]
scheme = "upwind"

[verification]
require_convergence = false
"#;

const HOT_GAS_AND_HEATER: &str = r#"
[[sources]]
name = "hot gas"
box = { lower = [0.3, 0.0, 0.0], upper = [0.5, 0.2, 0.1] }
mass = 0.002
temperature = 900.0

[[sources]]
name = "heater"
box = { lower = [1.0, 0.0, 0.0], upper = [1.2, 0.2, 0.1] }
power = 300.0
"#;

/// The species and a passive scalar of the mixture case, inserted before
/// `[initial]`, and the inlet values of both.
const MIXTURE: &str = r#"
[species]
names = ["CO2", "H2O", "O2", "N2"]
initial = { mass_fractions = { O2 = 0.23292 } }
properties = "mixture"
diffusion = "schmidt"
schmidt = 0.7

[scalars.tracer]
diffusivity = 2e-5
initial = 0.0
"#;

const MIXTURE_INLET: &str = r#"
[boundary.xmin.species]
mass_fractions = { O2 = 0.23292 }
[boundary.xmin.scalar.tracer]
value = 0.0
"#;

const MIXTURE_SOURCES: &str = r#"
[[sources]]
name = "draw-off"
box = { lower = [0.1, 0.0, 0.0], upper = [0.25, 0.2, 0.1] }
mass = -0.001

[[sources]]
name = "flue gas"
box = { lower = [0.3, 0.0, 0.0], upper = [0.5, 0.2, 0.1] }
profile = "1 + 4*y"
mass = 0.002
temperature = 900.0
composition = { mass_fractions = { CO2 = 0.2, H2O = 0.1, O2 = 0.05 } }
velocity = [0.5, 0.0, 0.0]
scalars = { tracer = 1.0 }

[[sources]]
name = "fan"
box = { lower = [0.8, 0.0, 0.0], upper = [1.0, 0.2, 0.1] }
force = [0.002, 0.0, 0.0]
drag = 0.001

[[sources]]
name = "cooler"
box = { lower = [1.3, 0.0, 0.0], upper = [1.5, 0.2, 0.1] }
conductance = 1.0
ambient = 350.0
"#;

fn mixture_case() -> String {
    DUCT.replace("[initial]\n", &format!("{MIXTURE}\n[initial]\n"))
        .replace(
            "[boundary.xmin.energy]\ntemperature = 300.0\n",
            &format!("[boundary.xmin.energy]\ntemperature = 300.0\n{MIXTURE_INLET}"),
        )
        + MIXTURE_SOURCES
}

fn run_text(text: &str, name: &str) -> FlowReport {
    let base = Path::new(env!("CARGO_MANIFEST_DIR"));
    let case = FlowCase::from_toml(text, base).unwrap();
    let dir = std::env::temp_dir().join(format!("foehncraft_{name}_{}", std::process::id()));
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

fn mixed_mean(rep: &FlowReport, field: &str, boundary: &str) -> f64 {
    let s = &rep.solves[0];
    s.scalars
        .iter()
        .find(|x| x.name == field)
        .unwrap_or_else(|| panic!("no scalar {field}"))
        .boundaries
        .iter()
        .find(|b| b.boundary == boundary)
        .and_then(|b| b.mixed_mean)
        .unwrap_or_else(|| panic!("no mixed mean of {field} at {boundary}"))
}

fn mass_flow(rep: &FlowReport, boundary: &str) -> f64 {
    rep.solves[0]
        .boundaries
        .iter()
        .find(|b| b.name == boundary)
        .unwrap_or_else(|| panic!("no boundary {boundary}"))
        .mass_flow
}

/// T with h_s(T) = h for c_p = 950 + 0.2 T.
fn temperature_of(h: f64) -> f64 {
    (-950.0 + (950.0f64 * 950.0 + 0.4 * h).sqrt()) / 0.2
}

fn enthalpy(t: f64) -> f64 {
    950.0 * t + 0.1 * t * t
}

#[test]
fn hot_mass_and_heat_set_the_outlet_temperature_of_the_heat_balance() {
    let rep = run_text(
        &(DUCT.to_string() + HOT_GAS_AND_HEATER),
        "volume_sources_hot_gas",
    );
    let s = &rep.solves[0];
    assert!(s.converged, "the duct did not converge");
    // the mass: what enters and what the source adds leaves
    let (m_in, m_out) = (-mass_flow(&rep, "xmin"), mass_flow(&rep, "xmax"));
    assert!((m_in - 0.005).abs() < 1e-12, "inlet {m_in}");
    assert!(
        (m_out / 0.007 - 1.0).abs() < 1e-8,
        "outlet {m_out} kg/s, 0.007 expected"
    );
    // the outlet temperature of the heat balance
    // ṁ_out h_s(T_out) = ṁ_in h_s(300) + ṁ_s h_s(900) + Q
    let h_out = (0.005 * enthalpy(300.0) + 0.002 * enthalpy(900.0) + 300.0) / 0.007;
    let t_exact = temperature_of(h_out);
    let t_out = mixed_mean(&rep, "temperature", "xmax");
    let rel = (t_out - t_exact) / (t_exact - 300.0);
    assert!(
        rel.abs() < 1e-3,
        "outlet {t_out} K, heat balance {t_exact} K: {rel:.2e} of the rise"
    );
    // the report of the sources: the sensible enthalpy of the hot gas,
    // 0.002 (h_s(900) − h_s(298.15)), and the heat
    let hot = s.sources.iter().find(|x| x.name == "hot gas").unwrap();
    let h_ref = 0.002 * (enthalpy(900.0) - enthalpy(298.15));
    let h = hot.enthalpy.unwrap();
    assert!(
        (h / h_ref - 1.0).abs() < 1e-6,
        "enthalpy {h} W, {h_ref} W expected"
    );
    let heater = s.sources.iter().find(|x| x.name == "heater").unwrap();
    assert_eq!(heater.heat, Some(300.0));
    assert_eq!(heater.enthalpy, None);
    // the ledger: the mass account and the first law close
    let b = s.balance.as_ref().unwrap();
    let mass = b.last.ledger.iter().find(|a| a.quantity == "mass").unwrap();
    assert!(mass.relative.abs() < 1e-10, "mass {}", mass.relative);
    assert!(
        mass.terms
            .iter()
            .any(|t| t.name == "volume sources" && (t.value - 0.002).abs() < 1e-15),
        "no mass row of the volume sources"
    );
    let law = &b.first_law[0];
    assert!(law.relative.abs() < 1e-6, "first law {}", law.relative);
}

#[test]
fn a_mixture_keeps_its_species_elements_and_scalars() {
    let rep = run_text(&mixture_case(), "volume_sources_mixture");
    let s = &rep.solves[0];
    assert!(s.converged, "the mixture duct did not converge");
    // the sink upstream takes 1 g/s of air, the source adds 2 g/s
    let m_out = mass_flow(&rep, "xmax");
    assert!((m_out / 0.006 - 1.0).abs() < 1e-8, "outlet {m_out} kg/s");
    // the outlet mixes what came in: Y_CO2 = 0.2·0.002/0.006, tracer
    // 0.002/0.006 (the sink takes pure air)
    for (f, exact) in [
        ("Y_CO2", 0.2 * 0.002 / 0.006),
        ("Y_H2O", 0.1 * 0.002 / 0.006),
        ("tracer", 0.002 / 0.006),
    ] {
        let v = mixed_mean(&rep, f, "xmax");
        assert!((v / exact - 1.0).abs() < 1e-6, "{f}: {v}, {exact} expected");
    }
    // bounded with the upwind scheme
    for sc in &s.scalars {
        assert!(sc.min >= 0.0, "{}: min {}", sc.name, sc.min);
    }
    let b = s.balance.as_ref().unwrap();
    for q in [
        "species CO2",
        "species H2O",
        "species O2",
        "species N2",
        "element C",
        "element H",
        "element O",
        "element N",
    ] {
        let a = b
            .last
            .ledger
            .iter()
            .find(|a| a.quantity == q)
            .unwrap_or_else(|| panic!("no account {q}"));
        assert!(
            a.relative.abs() < 1e-7,
            "{q}: relative imbalance {}",
            a.relative
        );
    }
    let law = &b.first_law[0];
    assert!(law.relative.abs() < 1e-6, "first law {}", law.relative);
    // the report: the draw-off takes the air at 300 K; the flue gas has
    // its chemical enthalpy apart; the cooler takes heat; the fan pushes
    let get = |n: &str| s.sources.iter().find(|x| x.name == n).unwrap();
    assert!((get("draw-off").mass + 0.001).abs() < 1e-15);
    assert!(get("flue gas").formation_enthalpy.unwrap() < 0.0);
    assert!(get("cooler").heat.unwrap() < 0.0);
    assert!(get("fan").force[0] > 0.0);
}

/// The flue gas next to a turbulent inlet (k-ε, 10 % intensity): with a
/// plain inlet the turbulent diffusion carries part of it back out through
/// the inlet, and the ledger books that diffusion (it took the molecular
/// diffusivity before BFB-4a, and 1.2 % of the carbon went unbooked); with
/// `convective_only` (the Danckwerts inlet) none leaves there and the
/// outlet carries the mixture of the mass flows.
#[test]
fn a_source_at_a_turbulent_inlet_books_or_stops_its_back_diffusion() {
    let turbulent = mixture_case()
        .replace("[initial]\n", "[turbulence]\nmodel = \"k-epsilon\"\n\n[initial]\n")
        .replace(
            "mass_flow = 0.005\n",
            "mass_flow = 0.005\nturbulence_intensity = 0.1\nturbulence_length_scale = 0.05\n",
        )
        .replace(
            "box = { lower = [0.3, 0.0, 0.0], upper = [0.5, 0.2, 0.1] }",
            "box = { lower = [0.0, 0.0, 0.0], upper = [0.2, 0.2, 0.1] }",
        )
        .replace(
            "[[sources]]\nname = \"draw-off\"\nbox = { lower = [0.1, 0.0, 0.0], upper = [0.25, 0.2, 0.1] }\nmass = -0.001\n\n",
            "",
        );
    assert!(turbulent.contains("k-epsilon") && turbulent.contains("upper = [0.2, 0.2, 0.1]"));
    assert!(!turbulent.contains("draw-off"));
    let inlet_diffusion = |rep: &FlowReport| {
        let b = rep.solves[0].balance.as_ref().unwrap();
        let a = b
            .last
            .ledger
            .iter()
            .find(|a| a.quantity == "element C")
            .unwrap();
        assert!(
            a.relative.abs() < 1e-7,
            "element C: relative imbalance {}",
            a.relative
        );
        a.terms
            .iter()
            .filter(|t| t.name == "diffusion" && t.boundary.as_deref() == Some("xmin"))
            .map(|t| t.value)
            .sum::<f64>()
    };
    let carbon = 0.002 * 0.2 * 12.0107 / 44.0095;
    let plain = run_text(&turbulent, "volume_sources_inlet_plain");
    assert!(
        plain.solves[0].converged,
        "the plain inlet did not converge"
    );
    let d = inlet_diffusion(&plain);
    assert!(
        d < -1e-3 * carbon,
        "carbon diffused out through the inlet: {d} kg/s"
    );
    let danckwerts = turbulent.replace(
        "[boundary.xmin.species]\n",
        "[boundary.xmin.species]\nconvective_only = true\n",
    );
    let rep = run_text(&danckwerts, "volume_sources_inlet_danckwerts");
    assert!(
        rep.solves[0].converged,
        "the Danckwerts inlet did not converge"
    );
    assert_eq!(inlet_diffusion(&rep), 0.0);
    let v = mixed_mean(&rep, "Y_CO2", "xmax");
    let exact = 0.2 * 0.002 / 0.007;
    assert!(
        (v / exact - 1.0).abs() < 1e-6,
        "Y_CO2 {v}, {exact} expected"
    );
}

/// A plug flow of constant density between slip walls: a jet of 2 g/s at
/// 2 m/s, a fan of 3 mN and a screen (drag 1 g/s) downstream, where the
/// velocity is that of the outlet. The momentum the boundaries see,
/// ṁ_out u_out − ṁ_in u_in + Σ F_b,x, is the momentum of the sources,
/// S_m u_s + F − β u_out.
const PLUG: &str = r#"
case_format = "0.7"

[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 0.2, 0.1]
cells = [80, 10, 1]

[materials.gas]
kind = "gas"
description = "a gas of constant density"
molar_mass = 0.0289647
density = 1.1766
specific_heat = 1005.0
conductivity = 0.03
viscosity = 5e-5

[fluid]
material = "gas"
temperature = 300.0
pressure_values = "gauge"

[initial]
velocity = [0.2, 0.0, 0.0]

[boundary.xmin]
type = "velocity-inlet"
velocity = [0.2, 0.0, 0.0]

[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0

[boundary.ymin]
type = "symmetry"
[boundary.ymax]
type = "symmetry"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"

[[sources]]
name = "jet"
box = { lower = [0.3, 0.0, 0.0], upper = [0.5, 0.2, 0.1] }
mass = 0.002
velocity = [2.0, 0.0, 0.0]

[[sources]]
name = "fan"
box = { lower = [0.8, 0.0, 0.0], upper = [1.0, 0.2, 0.1] }
force = [0.003, 0.0, 0.0]

[[sources]]
name = "screen"
box = { lower = [1.3, 0.0, 0.0], upper = [1.5, 0.2, 0.1] }
drag = 0.001

[solver]
tolerance = 1e-10
max_iterations = 1500
log_every = 500

[verification]
require_convergence = false
"#;

#[test]
fn a_plug_flow_takes_the_momentum_of_the_sources() {
    let rep = run_text(PLUG, "volume_sources_plug");
    let s = &rep.solves[0];
    assert!(s.converged, "the plug flow did not converge");
    let (rho, area) = (1.1766, 0.02);
    let m_in = -mass_flow(&rep, "xmin");
    let m_out = mass_flow(&rep, "xmax");
    assert!(
        (m_out - m_in - 0.002).abs() < 1e-12,
        "outlet {m_out}, inlet {m_in}"
    );
    let u_out = m_out / (rho * area);
    let walls: f64 = s.boundaries.iter().map(|b| b.force[0]).sum();
    let seen = m_out * u_out - m_in * 0.2 + walls;
    let given = 0.002 * 2.0 + 0.003 - 0.001 * u_out;
    assert!(
        (seen / given - 1.0).abs() < 5e-3,
        "the boundaries see {seen} N, the sources give {given} N"
    );
    // the report: E − β u per source
    let get = |n: &str| s.sources.iter().find(|x| x.name == n).unwrap().force[0];
    assert!((get("jet") - 0.004).abs() < 1e-15);
    assert!((get("fan") - 0.003).abs() < 1e-15);
    assert!((get("screen") / (-0.001 * u_out) - 1.0).abs() < 1e-3);
}

#[test]
fn a_ramped_source_closes_its_mass_in_every_step() {
    let text = DUCT
        .replace(
            r#"density = { form = "ideal-gas", source = "ideal gas, rho = p M / (R T)" }"#,
            "density = 1.1766",
        )
        .replace("density = \"variable\"\n", "")
        .replace(
            "[solver]\ntolerance = 1e-9\nmax_iterations = 1500\n",
            "[time]\nscheme = \"bdf2\"\ntime_step = 0.05\nsteps = 20\nstart_time = 0.0\n\n[solver]\n",
        )
        + &HOT_GAS_AND_HEATER
            .replace("mass = 0.002", "mass = \"0.002*min(t/0.5, 1)\"")
            .replace("power = 300.0", "power = \"300*(1 - exp(-t/0.3))\"");
    let rep = run_text(&text, "volume_sources_ramp");
    let s = &rep.solves[0];
    let b = s.balance.as_ref().unwrap();
    assert!(
        b.largest_mass_relative < 1e-10,
        "largest step mass imbalance {}",
        b.largest_mass_relative
    );
    let run = b.run.as_ref().unwrap();
    let mass = run.ledger.iter().find(|a| a.quantity == "mass").unwrap();
    // the implicit steps put in the source of their end time t_n:
    // Σ 0.002 min(t_n/0.5, 1) Δt over the 20 steps = 0.00155 kg (the exact
    // integral of the ramp, 0.0015 kg, differs by the time discretisation)
    let src: f64 = mass
        .terms
        .iter()
        .filter(|t| t.name == "volume sources")
        .map(|t| t.value)
        .sum();
    let steps: f64 = (1..=20)
        .map(|n| 0.002 * (f64::from(n) * 0.05 / 0.5).min(1.0) * 0.05)
        .sum();
    assert!(
        (src / steps - 1.0).abs() < 1e-12,
        "source over the run {src} kg, {steps} kg expected"
    );
    assert!(
        mass.relative.abs() < 1e-10,
        "mass over the run {}",
        mass.relative
    );
    let law = &b.first_law_run[0];
    assert!(
        law.relative.abs() < 1e-3,
        "first law of the run {}",
        law.relative
    );
}

fn code_of(text: &str) -> String {
    let base = Path::new(env!("CARGO_MANIFEST_DIR"));
    let e = match FlowCase::from_toml(text, base) {
        Err(e) => e,
        Ok(case) => {
            let dir = std::env::temp_dir().join(format!(
                "foehncraft_volume_sources_refused_{}",
                std::process::id()
            ));
            let r = run(&case, "refused", &dir, |_| {});
            let _ = std::fs::remove_dir_all(&dir);
            match r {
                Err(e) => e,
                Ok(_) => panic!("the case ran"),
            }
        }
    };
    foehncraft_flow::diag::of_error(&e).code.to_string()
}

#[test]
fn the_reader_names_what_it_refuses() {
    let base = DUCT.to_string();
    // a name twice
    let twice = base.clone()
        + "[[sources]]\nname = \"a\"\npower = 1.0\n[[sources]]\nname = \"a\"\npower = 2.0\n";
    assert_eq!(code_of(&twice), "SRC001");
    // mass put in without its temperature
    let cold = base.clone() + "[[sources]]\nname = \"a\"\nmass = 0.001\n";
    assert_eq!(code_of(&cold), "SRC002");
    // a negative mass with a temperature
    let sink = base.clone() + "[[sources]]\nname = \"a\"\nmass = -0.001\ntemperature = 400.0\n";
    assert_eq!(code_of(&sink), "SRC002");
    // nothing to put in
    let empty = base.clone() + "[[sources]]\nname = \"a\"\n";
    assert_eq!(code_of(&empty), "SRC002");
    // the Danckwerts key of an inlet in a source's composition
    let danckwerts = mixture_case().replace(
        "composition = { mass_fractions = { CO2 = 0.2, H2O = 0.1, O2 = 0.05 } }",
        "composition = { mass_fractions = { CO2 = 0.2, H2O = 0.1, O2 = 0.05 }, convective_only = true }",
    );
    assert_eq!(code_of(&danckwerts), "SRC002");
    // several ranks
    let ranks = base.clone() + "[run]\nranks = [2]\n[[sources]]\nname = \"a\"\npower = 1.0\n";
    assert_eq!(code_of(&ranks), "SRC003");
    // a box outside the duct
    let outside = base
        + "[[sources]]\nname = \"a\"\nbox = { lower = [3.0, 0.0, 0.0], upper = [4.0, 0.2, 0.1] }\npower = 1.0\n";
    assert_eq!(code_of(&outside), "SRC004");
}
