//! Stage 7, PR 7c: the low-Mach variable density ρ(T, p₀) (D151), checks
//! V7c.1 to V7c.3 of the stage 7c design: the exact balances of a heated
//! duct, the thermodynamic pressure of a closed volume heated uniformly,
//! and the mass and energy of a closed box heated on one side.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

/// R/M of the ideal gas of the cases (J/(kg K)): the molar mass of air.
const R_GAS: f64 = 8.314462618 / 0.0289647;
const CP: f64 = 1005.0;
const P_OP: f64 = 101_325.0;

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_vd_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn run_case(case: &FlowCase, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// The code and message a case text is refused with.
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

/// V7c.1: ideal gas heated by 100 K in a duct with slip walls. The mass
/// flux is the same at both ends, the heat ṁ c_p ΔT equals the source,
/// and the inlet pressure is the momentum flux difference G²(1/ρ_out −
/// 1/ρ_in) of the expanding gas.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn heated_duct_meets_the_one_dimensional_balances() {
    let rep = run_case(&parse(&text("vd_heated_duct.toml")), "duct");
    let s = &rep.solves[0];
    assert!(s.converged);
    let b = |n: &str| s.boundaries.iter().find(|b| b.name == n).unwrap();
    let (inl, outl) = (b("xmin"), b("xmax"));
    let rho_in = P_OP / (R_GAS * 300.0);
    let g = rho_in * 1.0; // ρ u at the inlet (kg/(m² s))
    let area = 0.1 * 0.01;
    assert!(
        ((-inl.mass_flow) - g * area).abs() < 1e-12 * g * area,
        "inlet mass flow {} against {}",
        -inl.mass_flow,
        g * area
    );
    assert!(
        (outl.mass_flow + inl.mass_flow).abs() < 1e-12 * g * area,
        "mass flows {} and {}",
        inl.mass_flow,
        outl.mass_flow
    );
    // the outlet temperature: Q = ṁ c_p ΔT
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let t_out = t
        .boundaries
        .iter()
        .find(|x| x.boundary == "xmax")
        .and_then(|x| x.mixed_mean)
        .unwrap();
    let q = 5.9131e5 * 0.2 * area;
    let dt_exact = q / (g * area * CP);
    assert!(
        ((t_out - 300.0) - dt_exact).abs() < 1e-4 * dt_exact,
        "outlet ΔT {} against {dt_exact}",
        t_out - 300.0
    );
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative.abs() < 1e-8, "heat imbalance {}", e.relative);
    // momentum: p_in − p_out = G² (1/ρ_out − 1/ρ_in)
    let rho_out = P_OP / (R_GAS * t_out);
    let dp = g * g * (1.0 / rho_out - 1.0 / rho_in);
    assert!(
        (inl.mean_pressure - outl.mean_pressure - dp).abs() < 2e-3 * dp,
        "pressure difference {} against {dp}",
        inl.mean_pressure - outl.mean_pressure
    );
    let d = s.density.as_ref().unwrap();
    assert_eq!(d.p0, P_OP);
    assert!(!d.closed_volume);
    assert!(d.mach_max.unwrap() < 0.01);
    assert!((d.rho_min - rho_out).abs() < 1e-3 * rho_out);
    // the kinetic-energy ledger books the pressure dilatation as physics
    let ke = &s.balance.as_ref().unwrap().last.kinetic_energy;
    assert!(ke.relative > -1e-2, "numerical dissipation {}", ke.relative);
}

/// V7c.1 with a mass-flow inlet (porous plan PM0, D279): the gas enters
/// with the mass flow ṁ = ρ_in u_in A of the velocity inlet. The inlet
/// takes the density of the inlet temperature, so the run gives the
/// velocity-inlet solution: the mass flow to round-off, the outlet
/// temperature and the inlet pressure to the solver tolerance.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn heated_duct_with_a_mass_flow_inlet_is_the_velocity_inlet_duct() {
    let area = 0.1 * 0.01;
    let rho_in = P_OP / (R_GAS * 300.0);
    let m_dot = rho_in * 1.0 * area;
    let duct = text("vd_heated_duct.toml");
    let mass = duct.replace(
        "type = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]\n[boundary.xmin.energy]",
        &format!("type = \"mass-flow-inlet\"\nmass_flow = {m_dot:.17e}\n[boundary.xmin.energy]"),
    );
    assert_ne!(mass, duct);
    let a = run_case(&parse(&duct), "duct_velocity");
    let b = run_case(&parse(&mass), "duct_mass_flow");
    let (sa, sb) = (&a.solves[0], &b.solves[0]);
    assert!(sb.converged);
    let bnd = |s: &foehncraft_flow::case::Solve, n: &str| {
        s.boundaries.iter().find(|b| b.name == n).unwrap().clone()
    };
    let inl = bnd(sb, "xmin");
    assert!(
        ((-inl.mass_flow) - m_dot).abs() < 1e-12 * m_dot,
        "inlet mass flow {} against {m_dot}",
        -inl.mass_flow
    );
    let t_out = |s: &foehncraft_flow::case::Solve| {
        let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
        t.boundaries
            .iter()
            .find(|x| x.boundary == "xmax")
            .and_then(|x| x.mixed_mean)
            .unwrap()
    };
    assert!(
        (t_out(sa) - t_out(sb)).abs() < 1e-6 * (t_out(sa) - 300.0),
        "outlet temperatures {} and {}",
        t_out(sa),
        t_out(sb)
    );
    let dp = |s: &foehncraft_flow::case::Solve| {
        bnd(s, "xmin").mean_pressure - bnd(s, "xmax").mean_pressure
    };
    assert!(
        (dp(sa) - dp(sb)).abs() < 1e-4 * dp(sa).abs(),
        "pressure differences {} and {}",
        dp(sa),
        dp(sb)
    );
}

/// V7c.2: a closed box of ideal gas at rest heated uniformly warms with
/// c_v: p₀(t) = p₀(0) T(t)/T₀, T(t) = T₀ + q''' t/(ρ₀ c_v), linear in t, so
/// exact at any Δt; the mass stays to round-off.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_box_heated_uniformly_warms_with_c_v() {
    let rep = run_case(&parse(&text("vd_closed_box_heating.toml")), "box");
    let s = &rep.solves[0];
    let rho0 = P_OP / (R_GAS * 300.0);
    let cv = CP - R_GAS;
    let t_end = 300.0 + 1.0e4 * 5.0 / (rho0 * cv);
    let p0 = P_OP * t_end / 300.0;
    let d = s.density.as_ref().unwrap();
    assert!(d.closed_volume);
    assert!((d.p0 - p0).abs() < 1e-10 * p0, "p₀ {} against {p0}", d.p0);
    assert!(
        (d.mass - d.mass_start).abs() < 1e-13 * d.mass_start,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    assert!(
        (t.max - t_end).abs() < 1e-8 * t_end,
        "T {} against {t_end}",
        t.max
    );
    assert!((t.min - t_end).abs() < 1e-8 * t_end);
    // without the pressure work the gas warms with c_p
    let none = text("vd_closed_box_heating.toml").replace(
        "thermodynamic_pressure = \"closed-volume\"",
        "thermodynamic_pressure = \"closed-volume\"\npressure_work = \"none\"",
    );
    let r2 = run_case(&parse(&none), "box_none");
    let t2 = r2.solves[0]
        .scalars
        .iter()
        .find(|x| x.name == "temperature")
        .unwrap()
        .max;
    let t_cp = 300.0 + 1.0e4 * 5.0 / (rho0 * CP);
    assert!((t2 - t_cp).abs() < 1e-8 * t_cp, "T {t2} against {t_cp}");
}

/// V7c.3: a closed box heated through one wall: the expansion drives a
/// flow, the mass stays to round-off, the mass ledger of the steps closes
/// with the storage, and p₀ is that of the mass at the final temperature.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn closed_box_heated_on_one_side_keeps_its_mass() {
    let rep = run_case(&parse(&text("vd_closed_box_side_heated.toml")), "side");
    let s = &rep.solves[0];
    let d = s.density.as_ref().unwrap();
    assert!(
        (d.mass - d.mass_start).abs() < 1e-13 * d.mass_start,
        "mass {} against {}",
        d.mass,
        d.mass_start
    );
    assert!(d.p0 > P_OP, "p₀ {} did not rise", d.p0);
    let bal = s.balance.as_ref().unwrap();
    assert!(
        bal.largest_mass_relative < 1e-8,
        "mass imbalance of a step {}",
        bal.largest_mass_relative
    );
    let e = s
        .scalars
        .iter()
        .find(|x| x.name == "temperature")
        .unwrap()
        .energy
        .as_ref()
        .unwrap();
    assert!(e.relative.abs() < 1e-6, "heat imbalance {}", e.relative);
}

/// The settings that have no low-Mach solution or are not built yet are
/// refused with their codes.
#[test]
fn variable_density_settings_are_checked() {
    let duct = text("vd_heated_duct.toml");
    // a constant density form
    let (c, m) = refused(&duct.replace(
        "density = { form = \"ideal-gas\", source = \"ideal gas, rho = p M / (R T)\" }",
        "density = 1.2",
    ));
    assert_eq!(c, "ENE009", "{m}");
    // a closed volume in an open domain
    let (c, m) = refused(&duct.replace(
        "density = \"variable\"",
        "density = \"variable\"\nthermodynamic_pressure = \"closed-volume\"",
    ));
    assert_eq!(c, "ENE009", "{m}");
    // a closed domain with a constant p₀
    let closed = text("vd_closed_box_heating.toml");
    let (c, m) = refused(&closed.replace(
        "thermodynamic_pressure = \"closed-volume\"",
        "thermodynamic_pressure = \"constant\"",
    ));
    assert_eq!(c, "BUO005", "{m}");
    // closed-volume without the variable density
    let (c, m) = refused(&closed.replace("density = \"variable\"\n", ""));
    assert_eq!(c, "ENE009", "{m}");
    // with the Boussinesq model
    let (c, m) = refused(&duct.replace(
        "[energy]",
        "[gravity]\nvector = [0.0, -9.81, 0.0]\n\n[buoyancy]\nmodel = \"boussinesq\"\n\n[energy]",
    ));
    assert_eq!(c, "ENE009", "{m}");
    // passive scalars run since step 35 (BFB-1a):
    // passive_scalars_with_variable_density_are_accepted
}

/// V7c.4: the manufactured solution (ρ = 1/T, a divergence-free mass flux,
/// the full stress with ⅔ of the trace, a closed volume) at second order
/// for velocity and temperature on nested hexahedra and polygons; SIMPLEC
/// gives the solution of the coupled algorithm.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn manufactured_solution_converges_at_second_order() {
    let t = text("vd_mms_steady.toml");
    for (kind, band) in [("hex", [1.8, 2.2]), ("poly", [1.8, 2.5])] {
        let rep = run_case(
            &parse(&t.replace("type = \"hex\"", &format!("type = \"{kind}\""))),
            &format!("mms_{kind}"),
        );
        let u = *rep.orders.last().unwrap();
        let tt = *rep.scalar_orders[0].1.last().unwrap();
        for (what, o) in [("velocity", u), ("temperature", tt)] {
            assert!(
                o >= band[0] && o <= band[1],
                "{kind}: {what} order {o} outside {band:?} ({:?}, {:?})",
                rep.orders,
                rep.scalar_orders
            );
        }
    }
    // SIMPLEC on the coarsest mesh: the same discrete solution
    let one = |alg: &str| {
        let c = t
            .replace("levels = [0, 1, 2]", "levels = [0]")
            .replace("algorithm = \"coupled\"", &format!("algorithm = \"{alg}\""));
        let rep = run_case(&parse(&c), &format!("mms_{alg}"));
        rep.solves[0].errors.as_ref().unwrap().l2
    };
    let (a, b) = (one("coupled"), one("simplec"));
    assert!((a - b).abs() < 1e-6 * a, "coupled {a}, SIMPLEC {b}");
}

/// Step 35, BFB-1a: the mean age of the gas (a passive scalar with the
/// source 1 per unit mass, zero at the inlet) in the heated duct of V7c.1.
/// The expanding gas speeds up from 1 to 4/3 m/s, so the age at the outlet
/// is ∫ dx/u = 0.4 + 0.2 · 3 ln(4/3) + 0.4 · 0.75 = 0.8726 s, not the 1 s
/// of a constant density; and ṁ τ_out equals the mass Σ ρ V in the duct
/// (the source ρ · 1 of every cell leaves through the outlet). First-order
/// upwind keeps that balance to round-off; the linear-upwind correction
/// at the outlet face misses 0.3 % of it (also with a constant density).
#[test]
fn mean_age_follows_the_expanding_gas() {
    let mut t = text("vd_heated_duct.toml");
    t.push_str(
        "\n[scalars.age]\ndiffusivity = 1e-6\ninitial = 0.0\nsource = 1.0\n\
         [boundary.xmin.scalar.age]\nvalue = 0.0\n\
         [solver.scalar]\ntolerance = 1e-10\nmax_iter = 500\nrelaxation = 1.0\nscheme = \"upwind\"\n",
    );
    let rep = run_case(&parse(&t), "age");
    let s = &rep.solves[0];
    assert!(s.converged);
    let age = s.scalars.iter().find(|x| x.name == "age").unwrap();
    let tau = age
        .boundaries
        .iter()
        .find(|x| x.boundary == "xmax")
        .and_then(|x| x.mixed_mean)
        .unwrap();
    let exact = 0.4 + 0.2 * 3.0 * (4.0_f64 / 3.0).ln() + 0.4 * 0.75;
    assert!(
        (tau - exact).abs() < 3e-4 * exact,
        "outlet age {tau} against {exact}"
    );
}

/// Passive scalars with a variable density are refused only with solid
/// regions or the all-speed form (step 35, BFB-1a).
#[test]
fn passive_scalars_with_variable_density_are_accepted() {
    let mut t = text("vd_heated_duct.toml");
    t.push_str("\n[scalars.age]\ndiffusivity = 1e-6\nsource = 1.0\n");
    let c = parse(&t);
    foehncraft_flow::density::validate(&c).unwrap();
}

/// Step 35, BFB-1a: a uniform passive scalar stays uniform while the gas
/// of the heated duct expands in time (the rows take −φ ∇·ṁ with the
/// continuity of the step, so a uniform φ has no source of its own).
#[test]
fn uniform_scalar_stays_uniform_in_an_expanding_gas() {
    let t = text("vd_heated_duct.toml").replace(
        "max_iterations = 2000",
        "outer_iterations = 20\n\n[time]\nscheme = \"bdf2\"\ntime_step = 0.02\nend_time = 0.4",
    );
    let mut t = t;
    t.push_str(
        "\n[scalars.tag]\ndiffusivity = 1e-5\ninitial = 1.0\n\
         [boundary.xmin.scalar.tag]\nvalue = 1.0\n",
    );
    let rep = run_case(&parse(&t), "tag");
    let s = rep.solves.last().unwrap();
    let tag = s.scalars.iter().find(|x| x.name == "tag").unwrap();
    assert!(
        (tag.min - 1.0).abs() < 1e-7 && (tag.max - 1.0).abs() < 1e-7,
        "tag between {} and {}",
        tag.min,
        tag.max
    );
}

/// Step 35, BFB-1b: a source that reads the temperature. The exposure
/// above 350 K (the time a gas parcel spends above it, source
/// `if(T > 350, 1, 0)`) at the outlet of the heated duct is the sum of
/// ρ V / ṁ over the cells above 350 K: half the heated section and the
/// 0.4 m behind it, at the cell temperatures of the linear rise.
#[test]
fn exposure_source_reads_the_temperature() {
    let mut t = text("vd_heated_duct.toml");
    t.push_str(
        "\n[scalars.exposure]\ndiffusivity = 1e-6\nsource = \"if(T > 350, 1, 0)\"\n\
         [boundary.xmin.scalar.exposure]\nvalue = 0.0\n\
         [solver.scalar]\ntolerance = 1e-10\nmax_iter = 500\nrelaxation = 1.0\nscheme = \"upwind\"\n",
    );
    let rep = run_case(&parse(&t), "exposure");
    let s = &rep.solves[0];
    assert!(s.converged);
    let e = s.scalars.iter().find(|x| x.name == "exposure").unwrap();
    let tau = e
        .boundaries
        .iter()
        .find(|x| x.boundary == "xmax")
        .and_then(|x| x.mixed_mean)
        .unwrap();
    let hot: f64 = (10..20)
        .map(|i| 0.01 * 300.0 / (300.0 + 100.0 * (i as f64 + 0.5) / 20.0))
        .sum();
    let exact = hot + 0.4 * 0.75;
    assert!(
        (tau - exact).abs() < 3e-4 * exact,
        "outlet exposure {tau} against {exact}"
    );
    assert!(e.min.abs() < 1e-9, "exposure before the heating {}", e.min);
}

/// A source that reads `T` needs the energy equation; a field the case
/// does not solve is an unknown name.
#[test]
fn field_sources_are_checked() {
    let base = text("vd_heated_duct.toml");
    // without [energy]: the case up to that table, then the boundaries
    // without their energy sub-tables
    let cut = base.split("\n[energy]").next().unwrap().to_string()
        + "\n[boundary.xmin]\ntype = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]\n\
           [boundary.xmax]\ntype = \"static-pressure-outlet\"\npressure = 0.0\n\
           [boundary.ymin]\ntype = \"slip-wall\"\n[boundary.ymax]\ntype = \"slip-wall\"\n\
           [boundary.zmin]\ntype = \"symmetry\"\n[boundary.zmax]\ntype = \"symmetry\"\n\
           [scalars.exposure]\ndiffusivity = 1e-6\nsource = \"if(T > 350, 1, 0)\"\n";
    let (code, msg) = refused(&cut);
    assert_eq!(code, "EXPR002", "{msg}");
    assert!(msg.contains("solution field"), "{msg}");
    let mut t = base.clone();
    t.push_str("\n[scalars.a]\ndiffusivity = 1e-6\nsource = \"agee + 1\"\n");
    let (code, msg) = refused(&t);
    assert!(msg.contains("agee"), "{code} {msg}");
}

/// Step 35, BFB-1: the Danckwerts inlet (`convective_only`). With a large
/// diffusivity the age, zero at a plain `value` inlet, diffuses out
/// through it; entering by convection only, ṁ τ_out is the mass Σ ρV of
/// the duct to the solver tolerance.
#[test]
fn convective_only_inlet_keeps_the_age_balance() {
    let run_age = |extra: &str| {
        let mut t = text("vd_heated_duct.toml");
        t.push_str(&format!(
            "\n[scalars.age]\ndiffusivity = 0.05\nsource = 1.0\n\
             [boundary.xmin.scalar.age]\nvalue = 0.0\n{extra}\
             [solver.scalar]\ntolerance = 1e-10\nmax_iter = 500\nrelaxation = 1.0\nscheme = \"upwind\"\n"
        ));
        let rep = run_case(&parse(&t), "danckwerts");
        let s = &rep.solves[0];
        let age = s.scalars.iter().find(|x| x.name == "age").unwrap();
        let tau = age
            .boundaries
            .iter()
            .find(|x| x.boundary == "xmax")
            .and_then(|x| x.mixed_mean)
            .unwrap();
        let m_out = s
            .boundaries
            .iter()
            .find(|b| b.name == "xmax")
            .unwrap()
            .mass_flow;
        (m_out * tau, s.density.as_ref().unwrap().mass)
    };
    let (out, mass) = run_age("convective_only = true\n");
    assert!(
        (out - mass).abs() < 1e-6 * mass,
        "ṁ τ {out} against Σ ρV {mass}"
    );
    let (out, mass) = run_age("");
    assert!(out < mass * 0.99, "a plain inlet: ṁ τ {out}, Σ ρV {mass}");
}

/// `[energy] pressure_work = "hydrostatic"` (D570): a gas that rises 1000 m
/// in a shaft without heat cools by g/c_p per metre, and what it loses is
/// ṁ g L, to round-off; without gravity the setting is refused.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_rising_gas_cools_by_the_dry_adiabatic_rate() {
    let base = text("vd_heated_duct.toml")
        .replace("upper = [1.0, 0.1, 0.01]", "upper = [1000.0, 100.0, 10.0]")
        .replace(
            "source = \"if(x > 0.4, if(x < 0.6, 5.9131e5, 0.0), 0.0)\"",
            "pressure_work = \"hydrostatic\"",
        );
    let (code, message) = refused(&base);
    assert_eq!(code, "ENE006", "{message}");
    let case = base.replacen(
        "[energy]",
        "[gravity]\nvector = [-9.81, 0.0, 0.0]\n\n[energy]",
        1,
    );
    let rep = run_case(&parse(&case), "shaft");
    let s = &rep.solves[0];
    assert!(s.converged);
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let e = t.energy.as_ref().unwrap();
    let work = P_OP / (R_GAS * 300.0) * 1000.0 * 9.81 * 1000.0; // ṁ g L
    assert!(
        (e.source + work).abs() < 1e-8 * work,
        "the work {} against {work}",
        -e.source
    );
    assert!(e.relative.abs() < 1e-8, "heat imbalance {}", e.relative);
    // the outlet reports its cell, half a cell of 10 m below the end
    let t_out = t
        .boundaries
        .iter()
        .find(|x| x.boundary == "xmax")
        .and_then(|x| x.mixed_mean)
        .unwrap();
    let exact = 300.0 - 9.81 * 995.0 / CP;
    assert!((t_out - exact).abs() < 0.03, "{t_out} K against {exact} K");
}
