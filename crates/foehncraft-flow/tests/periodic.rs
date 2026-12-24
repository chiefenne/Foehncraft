//! Stage 6, part 6p: translational periodic boundaries (D29) for the flow
//! and the passive scalars, with the heat-flux jump of D109 (1),
//! docs/verification/stage6.md.
//!
//! The case files of the gallery (`poiseuille_periodic.toml`,
//! `channel_heated_periodic.toml`, `pipe_heated_periodic.toml` on three
//! meshes each) also run in CI; the tests here use fewer meshes.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_periodic_{name}_{}", std::process::id()))
}

fn run_case(case: &FlowCase, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

/// A case file with `\n` line ends (a Windows checkout has `\r\n`).
fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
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

/// Periodic plane Poiseuille flow equals the open channel (spec 6p
/// acceptance): driven by its mass flow, the velocity error is that of the
/// open channel within a factor of two on the same meshes and the driving
/// force converges to 12 μ U / h² = 1.2 Pa/m; driven by that pressure
/// gradient on uniform meshes, the mass flow converges to 0.1 kg/s at
/// second order.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn periodic_poiseuille_equals_the_open_channel() {
    let two = |t: String| t.replace("levels = [0, 1, 2]", "levels = [0, 1]");
    let per = run_case(&parse(&two(text("poiseuille_periodic.toml"))), "mass");
    let open = run_case(&parse(&two(text("poiseuille_hex.toml"))), "open");
    assert!(per.failures.is_empty(), "{:?}", per.failures);
    for (p, o) in per.solves.iter().zip(&open.solves) {
        let (ep, eo) = (p.errors.as_ref().unwrap().l2, o.errors.as_ref().unwrap().l2);
        assert!(ep < 2.0 * eo, "periodic {ep:.3e}, open {eo:.3e}");
        let d = &p.periodic[0];
        assert_eq!((d.from.as_str(), d.to.as_str()), ("xmin", "xmax"));
        assert!((d.mass_flow - 0.1).abs() < 1e-12, "{}", d.mass_flow);
    }
    let beta = per.solves[1].periodic[0].driving_force;
    assert!((beta / 1.2 - 1.0).abs() < 2e-3, "driving force {beta}");

    let pg = two(text("poiseuille_periodic.toml"))
        .replace("mass_flow = 0.1 ", "pressure_gradient = 1.2 ")
        .replace("perturb = 0.15", "perturb = 0.0")
        .replace("expected_order = [1.8, 2.2]\n", "");
    let r = run_case(&parse(&pg), "gradient");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let e: Vec<f64> = r
        .solves
        .iter()
        .map(|s| {
            assert_eq!(s.periodic[0].driving_force, 1.2);
            (s.periodic[0].mass_flow / 0.1 - 1.0).abs()
        })
        .collect();
    let order = (e[0] / e[1]).log2();
    assert!((1.8..=2.2).contains(&order), "mass-flow errors {e:?}");
}

/// The channel with a square rib on its floor: a unit driving force raises
/// a pressure on the rib of its own (the drive of D29 on a blocked module).
fn ribbed(drive: &str) -> FlowReport {
    let t = text("poiseuille_periodic.toml")
        .replace(
            "perturb = 0.15",
            "remove = [ { lower = [0.75, 0.0, 0.0], upper = [1.25, 0.5, 0.1], name = \"rib\" } ]",
        )
        .replace("viscosity = 0.1", "viscosity = 0.02")
        .replace("mass_flow = 0.1 ", drive)
        .replace(
            "[boundary.ymax]",
            "[boundary.rib]\ntype = \"wall\"\n[boundary.ymax]",
        )
        .replace("relaxation = 0.9", "relaxation = 0.8")
        .replace("max_iterations = 5000", "max_iterations = 600");
    let (head, tail) = t.split_once("[analytic]").unwrap();
    let output = tail.split_once("[output]").unwrap().1;
    run_case(&parse(&format!("{head}[output]{output}")), "ribbed")
}

/// Driving a ribbed module by its mass flow converges, holds the mass flow
/// and gives the state of the pressure gradient it finds. With the response
/// of the uniform force alone this case diverged in its fourth iteration.
#[test]
fn a_ribbed_module_is_driven_by_its_mass_flow() {
    let r = ribbed("mass_flow = 0.1 ");
    assert!(
        r.solves[0].converged,
        "{} iterations",
        r.solves[0].iterations
    );
    let d = &r.solves[0].periodic[0];
    assert!((d.mass_flow - 0.1).abs() < 1e-10, "{}", d.mass_flow);
    // the open channel of this viscosity needs 0.24 Pa/m
    assert!(d.driving_force > 0.5, "{}", d.driving_force);
    let g = ribbed(&format!("pressure_gradient = {} ", d.driving_force));
    assert!(g.solves[0].converged);
    let m = g.solves[0].periodic[0].mass_flow;
    assert!((m / 0.1 - 1.0).abs() < 1e-5, "mass flow {m}");
}

/// The periodic heated channel (D111, spec 9.2): the heat-flux jump of
/// D109 (1) gives the temperature of the open channel; Nu approaches
/// 140/17 at second order, the jump is Q/ṁ = 4e-3 K and the bulk value at
/// the periodic plane is the given level.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn periodic_heated_channel_nusselt_number() {
    // two meshes: the first pair of the sweep converges slightly faster
    // than second order
    let t = text("channel_heated_periodic.toml")
        .replace("levels = [0, 1, 2]", "levels = [0, 1]")
        .replace("scalar_order = [1.8, 2.2]", "scalar_order = [1.8, 2.6]");
    let r = run_case(&parse(&t), "heated");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let (g, l, q, gamma) = (2e-3, 2.0, 1e-3, 1e-3);
    let exact = 140.0 / 17.0;
    let nu: Vec<f64> = r
        .solves
        .iter()
        .map(|s| {
            let sc = &s.scalars[0];
            let b = |n: &str| sc.boundaries.iter().find(|b| b.boundary == n).unwrap();
            let (ta, tb) = (b("xmin").mixed_mean.unwrap(), b("xmax").mixed_mean.unwrap());
            assert!((ta + 17.0 / 70.0).abs() < 1e-12, "bulk at xmin {ta}");
            assert!((tb - ta - g * l).abs() < 1e-12, "jump {}", tb - ta);
            assert!((b("ymin").flux - q).abs() < 1e-12, "{}", b("ymin").flux);
            let tw = 0.5 * (b("ymin").mean + b("ymax").mean) - g * l / 2.0;
            2.0 * q / (gamma * (tw - ta))
        })
        .collect();
    let order = ((nu[0] - exact) / (nu[1] - exact)).log2();
    assert!((1.6..=2.6).contains(&order), "Nu {nu:?}");
    assert!((nu[1] / exact - 1.0).abs() < 1e-2, "Nu {nu:?}");
    let o = &r.scalar_orders[0].1;
    assert!((1.8..=2.6).contains(&o[0]), "{o:?}");
}

/// Wrong periodic pairs and periodic scalar tables are refused with their
/// codes.
#[test]
fn bad_periodic_conditions_are_refused() {
    let t = text("channel_heated_periodic.toml");
    // a periodic boundary without a periodic partner
    let (code, msg) = refused(&t.replace(
        "[boundary.xmax]\ntype = \"periodic\"\n",
        "[boundary.xmax]\ntype = \"wall\"\n",
    ));
    assert_eq!(code, "BC030", "{msg}");
    // the driving on both sides
    let (code, msg) = refused(&t.replace(
        "[boundary.xmax]\ntype = \"periodic\"\n",
        "[boundary.xmax]\ntype = \"periodic\"\nmass_flow = 0.1\n",
    ));
    assert_eq!(code, "BC030", "{msg}");
    // a pair whose faces do not match (y periodic with x)
    let (code, msg) = refused(
        &t.replace("partner = \"xmax\"", "partner = \"ymax\"")
            .replace(
                "[boundary.xmax]\ntype = \"periodic\"\n",
                "[boundary.xmax]\ntype = \"periodic\"\npartner = \"ymin\"\n",
            )
            .replace(
                "[boundary.ymin]\ntype = \"wall\"\n[boundary.ymin.scalar.theta]\nflux = \"q\"\n",
                "[boundary.ymin]\ntype = \"periodic\"\n",
            )
            .replace(
                "[boundary.ymax]\ntype = \"wall\"\n[boundary.ymax.scalar.theta]\nflux = \"q\"\n",
                "[boundary.ymax]\ntype = \"periodic\"\n",
            ),
    );
    assert_eq!(code, "BC030", "{msg}");
    // a value on a periodic boundary
    let (code, msg) = refused(&t.replace("periodic = \"heat-flux\"", "value = 0.0"));
    assert_eq!(code, "SCAL001", "{msg}");
    // the mode on both sides of the pair
    let (code, msg) = refused(&t.replace(
        "[boundary.xmax]\ntype = \"periodic\"\n",
        "[boundary.xmax]\ntype = \"periodic\"\n[boundary.xmax.scalar.theta]\nperiodic = \"periodic\"\n",
    ));
    assert_eq!(code, "SCAL001", "{msg}");
    // the heat-flux mode with a fixed wall value (D109 (4))
    let (code, msg) = refused(&t.replace(
        "[boundary.ymax.scalar.theta]\nflux = \"q\"",
        "[boundary.ymax.scalar.theta]\nvalue = 0.0",
    ));
    assert_eq!(code, "SCAL001", "{msg}");
    assert!(msg.contains("heat-flux"), "{msg}");
    // `periodic` on a wall
    let (code, msg) = refused(&t.replace(
        "[boundary.ymax.scalar.theta]\nflux = \"q\"",
        "[boundary.ymax.scalar.theta]\nperiodic = \"periodic\"",
    ));
    assert_eq!(code, "SCAL001", "{msg}");
}

/// The heated duct of the variable density (V7c.1, `vd_heated_duct.toml`)
/// with its sides as a periodic pair in place of the slip walls (stage H1): a pair without a driving beside an inlet and an outlet
/// runs with the variable density and gives the same one-dimensional
/// balances, with no warning of an undriven pair (BC031). A pair with a
/// driving is refused (ENE006).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn heated_duct_runs_with_periodic_sides() {
    let slip = "[boundary.ymin]\ntype = \"slip-wall\"\n[boundary.ymin.energy]\nheat_flux = 0.0\n\
                [boundary.ymax]\ntype = \"slip-wall\"\n[boundary.ymax.energy]\nheat_flux = 0.0\n";
    let duct = text("vd_heated_duct.toml");
    assert!(duct.contains(slip), "the duct lost its slip walls");
    let periodic = duct.replace(
        slip,
        "[boundary.ymin]\ntype = \"periodic\"\npartner = \"ymax\"\n\
         [boundary.ymax]\ntype = \"periodic\"\n",
    );
    let rep = run_case(&parse(&periodic), "duct_periodic");
    assert!(
        !rep.findings.iter().any(|w| w.code == "BC031"),
        "{:?}",
        rep.findings
    );
    let s = &rep.solves[0];
    assert!(s.converged);
    let b = |n: &str| s.boundaries.iter().find(|b| b.name == n).unwrap();
    let (inl, outl) = (b("xmin"), b("xmax"));
    // the ideal gas of the case: air at 1 atm
    let (r_gas, cp, p_op) = (8.314462618 / 0.0289647, 1005.0, 101_325.0);
    let rho_in = p_op / (r_gas * 300.0);
    let g = rho_in * 1.0;
    let area = 0.1 * 0.01;
    assert!(
        (outl.mass_flow + inl.mass_flow).abs() < 1e-12 * g * area,
        "mass flows {} and {}",
        inl.mass_flow,
        outl.mass_flow
    );
    let t = s.scalars.iter().find(|x| x.name == "temperature").unwrap();
    let t_out = t
        .boundaries
        .iter()
        .find(|x| x.boundary == "xmax")
        .and_then(|x| x.mixed_mean)
        .unwrap();
    let dt_exact = 5.9131e5 * 0.2 * area / (g * area * cp);
    assert!(
        ((t_out - 300.0) - dt_exact).abs() < 1e-4 * dt_exact,
        "outlet ΔT {} against {dt_exact}",
        t_out - 300.0
    );
    let e = t.energy.as_ref().unwrap();
    assert!(e.relative.abs() < 1e-8, "heat imbalance {}", e.relative);
    let rho_out = p_op / (r_gas * t_out);
    let dp = g * g * (1.0 / rho_out - 1.0 / rho_in);
    assert!(
        (inl.mean_pressure - outl.mean_pressure - dp).abs() < 2e-3 * dp,
        "pressure difference {} against {dp}",
        inl.mean_pressure - outl.mean_pressure
    );
    // a driven pair has no low-Mach form here
    let (c, m) = refused(&periodic.replace(
        "partner = \"ymax\"\n",
        "partner = \"ymax\"\nmass_flow = 0.1\n",
    ));
    assert_eq!(c, "ENE006", "{m}");
}

/// A periodic pair that nothing drives gives the warning BC031 (a
/// decaying flow), and the resolved case reads back to the same case.
#[test]
fn undriven_pair_warns_and_resolved_case_reads_back() {
    let t = text("poiseuille_periodic.toml");
    let c = parse(&t);
    let back = FlowCase::from_toml(&c.resolved_toml().unwrap(), &cases()).unwrap();
    assert_eq!(back.boundary, c.boundary);
    let quiet = t
        .replace("mass_flow = 0.1 ", "# ")
        .replace("levels = [0, 1, 2]", "levels = [0]")
        .replace("max_iterations = 5000", "max_iterations = 3")
        .replace("require_convergence = true", "require_convergence = false")
        .replace("expected_order = [1.8, 2.2]\n", "");
    let r = run_case(&parse(&quiet), "undriven");
    assert!(
        r.findings.iter().any(|w| w.code == "BC031"),
        "{:?}",
        r.findings
    );
}

/// A transient periodic run with a heat-flux scalar continued from a
/// restart file ends bit-identically to the run without the interruption
/// (D42): the driving force is part of the restart file.
#[cfg(feature = "hdf5")]
#[test]
fn periodic_restart_continues_bit_identically() {
    use foehncraft_flow::restart;
    let case = |extra: &str| {
        let t = text("channel_heated_periodic.toml")
            .replace("cells = [32, 16, 1]", "cells = [8, 6, 1]")
            .replace("levels = [0, 1, 2]", "levels = [0]")
            .replace("expected_order = [1.8, 2.2]\n", "")
            .replace("scalar_order = [1.8, 2.2]\n", "")
            .replace("require_convergence = true", "require_convergence = false")
            .replace("relaxation = 0.9", "relaxation = 1.0");
        parse(&format!(
            "{t}\n[time]\nscheme = \"bdf2\"\ntime_step = 0.05\nsteps = 12\n{extra}\n"
        ))
    };
    let da = out("restart_full");
    let ra = run(&case("[run]\nrestart_at = [6]"), "full", &da, |_| {}).unwrap();
    assert!(ra.failures.is_empty(), "{:?}", ra.failures);
    let from = da.join("restart_000006.h5");
    let db = out("restart_cont");
    let rb = run(
        &case(&format!("[run]\nrestart = '{}'", from.display())),
        "cont",
        &db,
        |_| {},
    )
    .unwrap();
    assert!(rb.failures.is_empty(), "{:?}", rb.failures);
    let a = restart::read(&da.join("restart.h5")).unwrap();
    let b = restart::read(&db.join("restart.h5")).unwrap();
    assert_eq!(a.state.periodic_force.len(), 1);
    assert!(a.state.periodic_force[0] > 0.0);
    assert_eq!(a.state.periodic_force, b.state.periodic_force);
    assert_eq!(
        a.state.scalars, b.state.scalars,
        "the continued scalar differs"
    );
    assert_eq!(a.state.u.x, b.state.u.x);
    assert_eq!(a.state.p, b.state.p);
    let _ = std::fs::remove_dir_all(&da);
    let _ = std::fs::remove_dir_all(&db);
}

/// Taylor–Couette flow in a 45° sector about the x axis whose sides are a
/// turned periodic pair: the case text of the turned-pair tests.
fn sector_case(pair: &str) -> String {
    format!(
        "case_format = \"0.7\"\n\
         [mesh.generate]\ntype = \"hex\"\ndimension = 3\nlower = [0.0, 0.05, 0.0]\n\
         upper = [0.01, 0.10, 1.0]\ncells = [2, 8, 4]\nwedge = 45.0\n\
         [fluid]\ndensity = 1.0\nviscosity = 5e-4\npressure_values = \"gauge\"\n\
         [flow]\nconvection = true\n\
         [boundary.ymin]\ntype = \"wall\"\nvelocity = [0.0, \"-10 * z\", \"10 * y\"]\n\
         [boundary.ymax]\ntype = \"wall\"\n\
         [boundary.xmin]\ntype = \"symmetry\"\n[boundary.xmax]\ntype = \"symmetry\"\n\
         {pair}\
         [solver]\nmax_iterations = 5\n\
         [output]\nvtkhdf = false\nwall_csv = false\n"
    )
}

/// The keys of a turned pair (`rotation_angle`, `rotation_axis`,
/// `rotation_origin`) are read and checked, and the sides of a sector are
/// matched: either side may carry the turn (the other one the opposite
/// turn); a turn of the wrong sense finds no partners, and what the turned
/// pair does not run with yet is refused by name (BC030).
#[test]
fn turned_pair_keys_are_read_and_matched() {
    let turned = "[boundary.zmin]\ntype = \"periodic\"\npartner = \"zmax\"\n\
                  rotation_angle = 45.0\nrotation_axis = [2.0, 0.0, 0.0]\n\
                  [boundary.zmax]\ntype = \"periodic\"\n";
    let coupled = |t: String| t.replace("[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    let (code, msg) = refused(&coupled(sector_case(turned)));
    assert_eq!(code, "BC030", "{msg}");
    assert!(msg.contains("the coupled or the PISO algorithm"), "{msg}");
    // the turn given on the other side, in the opposite sense
    let (code, msg) = refused(&coupled(sector_case(
        "[boundary.zmin]\ntype = \"periodic\"\n\
         [boundary.zmax]\ntype = \"periodic\"\npartner = \"zmin\"\n\
         rotation_angle = -45.0\nrotation_axis = [1.0, 0.0, 0.0]\n",
    )));
    assert!(
        msg.contains("the coupled or the PISO algorithm"),
        "{code}: {msg}"
    );
    // without the refused setting it runs (its five iterations do not
    // converge: that is the only finding)
    let c = parse(&sector_case(turned));
    let r = run_case(&c, "turned");
    assert!(
        r.failures
            .iter()
            .all(|f| f.contains("not converged in 5 outer iterations")),
        "{:?}",
        r.failures
    );
    // the wrong sense finds no partners
    let (code, msg) = refused(&sector_case(&turned.replace("= 45.0", "= -45.0")));
    assert_eq!(code, "BC030", "{msg}");
    assert!(msg.contains("turned copies"), "{msg}");
    // a turn on both sides, a turn and a translation, an axis without an
    // angle, a driving, an angle that is no turn
    for (bad, says) in [
        (
            turned.replace(
                "[boundary.zmax]\ntype = \"periodic\"\n",
                "[boundary.zmax]\ntype = \"periodic\"\nrotation_angle = -45.0\n",
            ),
            "on both",
        ),
        (
            turned.replace(
                "rotation_angle",
                "translation = [0.0, 0.0, 1.0]\nrotation_angle",
            ),
            "not both",
        ),
        (
            turned.replace("rotation_angle = 45.0\n", ""),
            "need `rotation_angle`",
        ),
        (
            turned.replace("rotation_angle", "mass_flow = 0.1\nrotation_angle"),
            "cannot take `mass_flow`",
        ),
        (turned.replace("= 45.0", "= 360.0"), "not a turn"),
    ] {
        let (code, msg) = refused(&sector_case(&bad));
        assert_eq!(code, "BC030", "{msg}");
        assert!(msg.contains(says), "{says}: {msg}");
    }
}

/// A turned pair passes the case checks on a GPU backend (GPU plan G9):
/// the face kernels that turn the neighbour's values are the device
/// kernels of every backend and the coupled momentum solve reads its rows
/// from the device. A build without the `cuda` feature refuses at the
/// device, not with BC030; a build with it on a machine with a GPU runs.
#[test]
fn turned_pair_is_not_refused_on_the_gpu() {
    let turned = "[boundary.zmin]\ntype = \"periodic\"\npartner = \"zmax\"\n\
                  rotation_angle = 45.0\nrotation_axis = [1.0, 0.0, 0.0]\n\
                  [boundary.zmax]\ntype = \"periodic\"\n";
    let t = format!("{}\n[run]\nbackend = \"cuda\"\n", sector_case(turned));
    let c = parse(&t);
    if let Err(e) = run(&c, "turned_gpu", &out("turned_gpu"), |_| {}) {
        let code = diag::of_error(&e).code.to_string();
        assert_ne!(code, "BC030", "{e:#}");
        assert!(format!("{e:#}").to_lowercase().contains("cuda"), "{e:#}");
    }
}

/// Laminar Taylor–Couette flow in a 45° sector whose sides are a turned
/// periodic pair (`taylor_couette_sector.toml`, two of its three meshes):
/// the swirl and a passive scalar cross the pair turned, the velocity and
/// the scalar converge to the exact solutions at second order.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn taylor_couette_sector_with_a_turned_pair_is_second_order() {
    let t = text("taylor_couette_sector.toml").replace("levels = [0, 1, 2]", "levels = [0, 1]");
    let r = run_case(&parse(&t), "sector");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let e: Vec<f64> = r
        .solves
        .iter()
        .map(|s| s.errors.as_ref().unwrap().l2)
        .collect();
    // 7.3e-3 and 1.5e-3 (the 1° wedge on the same radial cells: 6.8e-3)
    assert!(e[0] < 8e-3 && e[1] < 1.7e-3, "{e:?}");
    let order = (e[0] / e[1]).log2();
    assert!(order > 1.8, "order {order}");
}

/// A sector that reaches its axis (D29): the solid-body rotation in a
/// turning drum converges to the exact solution at second order, with the
/// turn across the pair taken implicitly (taken explicitly, the iteration
/// diverged near the axis).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn rotating_drum_sector_reaches_the_axis() {
    let t = text("rotating_drum_sector.toml").replace("levels = [0, 1, 2]", "levels = [0, 1]");
    let r = run_case(&parse(&t), "drum");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let e: Vec<f64> = r
        .solves
        .iter()
        .map(|s| s.errors.as_ref().unwrap().l2)
        .collect();
    // 7.7e-4 and 1.3e-4
    assert!(e[0] < 1e-3 && e[1] < 2e-4, "{e:?}");
    let order = (e[0] / e[1]).log2();
    assert!(order > 1.8, "order {order}");
}

/// One cell across the angle of a sector to the axis: every cell is its
/// own turned neighbour, and the run converges (the error is that of one
/// cell for 45 degrees).
#[test]
fn a_cell_that_is_its_own_turned_neighbour_runs() {
    let t = text("rotating_drum_sector.toml")
        .replace("cells = [2, 16, 6]", "cells = [2, 8, 1]")
        .replace("levels = [0, 1, 2]", "levels = [0]")
        .replace("max_iterations = 3000", "max_iterations = 1500")
        .replace("tolerance = 1e-10", "tolerance = 1e-8")
        .replace("relaxation = 0.98", "relaxation = 0.7");
    let r = run_case(&parse(&t), "drum_axis_cell");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    // 5.2e-2
    let e = r.solves[0].errors.as_ref().unwrap().l2;
    assert!(e < 8e-2, "{e}");
}
