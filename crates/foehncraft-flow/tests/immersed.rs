//! L13 stage 1: immersed bodies by Brinkman penalisation (D226).
//!
//! Plane Poiseuille flow between two penalised walls that do not lie on
//! cell faces, driven by a pressure gradient through a periodic pair: the
//! mass flow converges to the exact ρ G H³ / (12 μ) per depth as the mesh
//! is refined (about first order: the wall is smeared over one cell); the
//! SIMPLEC and the coupled solver give the same mass flow; the settings that
//! do not go with a penalised body are refused.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_immersed_{name}_{}", std::process::id()))
}

fn run_case(case: &FlowCase, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// The channel between y = 0.13 and y = 0.87 (H = 0.74 m) in a box mesh of
/// height 1 with `ny` cells; the walls are two penalised boxes.
fn channel(ny: usize, k: f64, extra: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.5, 1.0, 0.1]
cells = [4, {ny}, 1]
[fluid]
density = 1.0
viscosity = 0.1
pressure_values = "gauge"
[immersed]
permeability = {k:e}
[[immersed.body]]
name = "lower"
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [2.0, 0.13, 1.0]
[[immersed.body]]
name = "upper"
shape = "box"
lower = [-1.0, 0.87, -1.0]
upper = [2.0, 2.0, 1.0]
[boundary.xmin]
type = "periodic"
partner = "xmax"
pressure_gradient = 1.2
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-9
max_iterations = 3000
{extra}
[output]
vtkhdf = false
wall_csv = false
"#
    )
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

/// The exact mass flow ρ G H³ / (12 μ) × depth (kg/s).
const EXACT: f64 = 1.2 * 0.74 * 0.74 * 0.74 / (12.0 * 0.1) * 0.1;

fn mass_flow(r: &FlowReport) -> f64 {
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    r.solves[0].periodic[0].mass_flow
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn penalised_poiseuille_converges_to_the_exact_mass_flow() {
    let mut err = Vec::new();
    for ny in [16, 32, 64] {
        let r = run_case(&parse(&channel(ny, 1e-8, "")), &format!("pois{ny}"));
        let m = mass_flow(&r);
        err.push((m - EXACT).abs() / EXACT);
        // the walls carry the driving force: Σ s u over both bodies equals
        // G times the volume of the box (fluid and solid, at the steady
        // state the solid cells take their share of G V too)
        let f: f64 = r.solves[0].immersed.iter().map(|b| b.force[0]).sum();
        let gv = 1.2 * 0.5 * 1.0 * 0.1;
        assert!((f / gv - 1.0).abs() < 1e-4, "{ny}: force {f}, G V {gv}");
    }
    // measured 20.5, 8.5, 2.3 %: first order or better
    assert!(err[0] < 0.25 && err[1] < 0.10 && err[2] < 0.03, "{err:?}");
    assert!(err[1] < 0.6 * err[0] && err[2] < 0.6 * err[1], "{err:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn coupled_and_simplec_give_the_same_penalised_flow() {
    // a sink about 10⁵ times the fluid diagonal: the coupled solver
    // converges from rest (with 10⁷, K = 1e-8, its linear solver breaks
    // down; the gap is written in features.toml)
    let s = mass_flow(&run_case(&parse(&channel(32, 1e-6, "")), "simplec"));
    let c = mass_flow(&run_case(
        &parse(&channel(32, 1e-6, "algorithm = \"coupled\"")),
        "coupled",
    ));
    assert!((s / c - 1.0).abs() < 1e-5, "SIMPLEC {s}, coupled {c}");
}

fn refused(text: &str) -> String {
    let e = match FlowCase::from_toml(text, &cases()) {
        Err(e) => e,
        Ok(c) => match run(&c, "refused", &out("refused"), |_| {}) {
            Err(e) => e,
            Ok(_) => panic!("the case was accepted"),
        },
    };
    diag::of_error(&e).code.to_string()
}

#[test]
fn unsupported_settings_are_refused() {
    let base = channel(8, 1e-8, "");
    assert_eq!(
        refused(&base.replace("permeability = 1e-8\n", "")),
        "IMM101"
    );
    assert_eq!(
        refused(&base.replace("upper = [2.0, 0.13, 1.0]", "upper = [2.0, -2.0, 1.0]")),
        "IMM101"
    );
    let turb = base.replace(
        "[immersed]",
        "[turbulence]\nmodel = \"k-omega-sst\"\n\n[immersed]",
    );
    assert_eq!(refused(&turb), "IMM102");
}

/// A case file of the catalogue with `\n` line ends (a Windows checkout
/// has `\r\n`, and the tests edit the text line by line).
fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

/// The manufactured solution of the penalised equations (a smooth solid
/// fraction, the sink everywhere): second order on hexahedra and polygons,
/// as without the sink. On the triangular prisms of `type = "tet"` the
/// same solution without the sink does not converge either (a gap of the
/// flow discretisation on that mesh, not of the penalisation; features.toml).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn manufactured_penalised_solution_converges_at_second_order() {
    let t = text("immersed_mms.toml");
    for (kind, band) in [("hex", [1.9, 2.1]), ("poly", [1.9, 2.2])] {
        let rep = run_case(
            &parse(&t.replace("type = \"hex\"", &format!("type = \"{kind}\""))),
            &format!("mms_{kind}"),
        );
        let o = *rep.orders.last().unwrap();
        // measured 2.00 (hex) and 2.05 (poly) on the finest pair
        assert!(
            o >= band[0] && o <= band[1],
            "{kind}: order {o} outside {band:?} ({:?})",
            rep.orders
        );
    }
}

/// A channel with a grey plug (the design region, γ = `start`) and one
/// design update after the flow has converged: Φ and Σ ∂Φ/∂γ of the
/// report.
fn plug(start: f64, stokes: bool) -> (f64, f64) {
    let c = format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.0, 1.0, 0.05]
cells = [40, 20, 1]
[fluid]
density = 1.0
viscosity = {mu}
pressure_values = "gauge"
[flow]
convection = {conv}
[immersed]
permeability = 1e-3
[immersed.topology]
lower = [0.7, 0.2, -1.0]
upper = [1.2, 0.8, 1.0]
fluid_fraction = 0.5
start = {start:?}
every = 1000000
designs = 1
[boundary.xmin]
type = "velocity-inlet"
profile = "parabolic"
max_velocity = 1.0
profile_axes = ["y"]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-12
max_iterations = 20000
[output]
vtkhdf = false
wall_csv = false
"#,
        mu = if stokes { 1.0 } else { 0.05 },
        conv = !stokes,
    );
    let r = run_case(&parse(&c), &format!("plug{start}{stokes}"));
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let t = r.solves[0].topology.as_ref().expect("topology report");
    (t.first_objective, t.first_gradient)
}

/// The gradient of the topology search (self-adjoint, no adjoint solve)
/// against central differences of converged runs. For Stokes flow it is
/// the exact derivative of the continuous problem; the discrete operator is
/// self-adjoint up to the pressure-stabilising Rhie–Chow term, which
/// vanishes as the mesh is refined: 8e-5 relative on these 40 × 20 cells,
/// 3e-6 on 80 × 40. With convection it is an approximation (Re = 20: 0.5 %).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_gradient_matches_central_differences() {
    let d = 1e-3;
    for (stokes, tol) in [(true, 2e-4), (false, 2e-2)] {
        let (_, g) = plug(0.5, stokes);
        let (fp, _) = plug(0.5 + d, stokes);
        let (fm, _) = plug(0.5 - d, stokes);
        let fd = (fp - fm) / (2.0 * d);
        assert!(g < 0.0, "more fluid must lower the power: {g}");
        assert!(
            (g / fd - 1.0).abs() < tol,
            "stokes {stokes}: gradient {g}, central difference {fd}"
        );
    }
}

/// The pipe bend of Borrvall & Petersson (2003): the search converges to a
/// black-and-white design with the fluid volume held, the power falls by
/// an order of magnitude, the surface is written.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_search_of_a_pipe_bend() {
    let t =
        text("immersed_topology_bend.toml").replace("cells = [60, 60, 1]", "cells = [30, 30, 1]");
    let dir = out("bend");
    let r = run(&parse(&t), "bend", &dir, |_| {}).unwrap();
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let tp = s.topology.as_ref().expect("topology report");
    assert!(tp.converged, "{tp:?}");
    assert!((tp.fluid_fraction - 0.25).abs() < 1e-3, "{tp:?}");
    assert!(tp.grey < 0.12, "{tp:?}");
    assert!(tp.objective < 0.15 * tp.first_objective, "{tp:?}");
    assert!(tp.triangles > 0 && tp.surface_area > 0.0, "{tp:?}");
    let stl = std::fs::read_to_string(dir.join("topology.stl")).unwrap();
    assert!(stl.starts_with("solid topology"));
    assert!(dir.join("topology.csv").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// The pipe bend with the three-field scheme (step 30, T1a): Helmholtz
/// filter, Heaviside projection and four continuation stages. The search
/// goes through all stages and ends in a black-and-white design with the
/// fluid volume held; the power falls by an order of magnitude. The
/// thresholds are those of the plain bend with a margin for the filter.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_search_with_the_helmholtz_filter_projection_and_stages() {
    let t = text("immersed_topology_bend_helmholtz.toml")
        .replace("cells = [60, 60, 1]", "cells = [30, 30, 1]")
        .replace("filter_radius = 0.03", "filter_radius = 0.06");
    let dir = out("bend_helmholtz");
    let r = run(&parse(&t), "bend_helmholtz", &dir, |_| {}).unwrap();
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    let tp = s.topology.as_ref().expect("topology report");
    assert!((tp.fluid_fraction - 0.25).abs() < 5e-3, "{tp:?}");
    assert!(tp.grey < 0.2, "{tp:?}");
    assert!(tp.objective < 0.3 * tp.first_objective, "{tp:?}");
    let csv = std::fs::read_to_string(dir.join("topology.csv")).unwrap();
    let last_stage: usize = csv
        .lines()
        .filter(|l| l.starts_with(|c: char| c.is_ascii_digit()))
        .map(|l| l.rsplit(',').next().unwrap().parse().unwrap())
        .max()
        .unwrap();
    assert_eq!(last_stage, 4, "all four stages ran");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The bend with a fixed solid cylinder on the straight line from inlet to
/// outlet (a `[[immersed.body]]` beside the design): the search still holds
/// the fluid volume, and the obstacle costs power, so Φ ends above that of the
/// free bend on the same mesh.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_search_goes_around_a_fixed_obstacle() {
    let shrink = |t: String| {
        t.replace("cells = [60, 60, 1]", "cells = [30, 30, 1]")
            .replace("filter_radius = 0.03", "filter_radius = 0.06")
    };
    let mut phi = Vec::new();
    for (name, file) in [
        ("bend_free30", "immersed_topology_bend_helmholtz.toml"),
        ("bend_obstacle30", "immersed_topology_bend_obstacle.toml"),
    ] {
        let dir = out(name);
        // the same fluid fraction in both, so that only the obstacle differs
        let t = shrink(text(file)).replace("fluid_fraction = 0.3", "fluid_fraction = 0.25");
        let r = run(&parse(&t), name, &dir, |_| {}).unwrap();
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        let s = &r.solves[0];
        assert!(s.converged);
        let tp = s.topology.as_ref().expect("topology report");
        assert!((tp.fluid_fraction - 0.25).abs() < 5e-3, "{tp:?}");
        phi.push(tp.objective);
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert!(phi[1] > phi[0], "the obstacle must cost power: {phi:?}");
}

/// MMA (step 30, T1b) on the 30 × 30 bend: the same problem as the optimality
/// criteria gives the same power (measured: 1.6 % apart), and the least
/// fluid volume at a power limit of 0.6 W ends on the limit with less fluid
/// than the 0.25 of the other problem (measured: Φ = 0.6000 W, fluid 0.2146).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_search_with_mma_matches_oc_and_meets_the_power_limit() {
    let shrink = |t: String| {
        t.replace("cells = [60, 60, 1]", "cells = [30, 30, 1]")
            .replace("filter_radius = 0.03", "filter_radius = 0.06")
    };
    let mut res = Vec::new();
    for (name, file) in [
        ("t1b_oc", "immersed_topology_bend_helmholtz.toml"),
        ("t1b_mma", "immersed_topology_bend_mma.toml"),
        ("t1b_vol", "immersed_topology_bend_min_volume.toml"),
    ] {
        let dir = out(name);
        let r = run(&parse(&shrink(text(file))), name, &dir, |_| {}).unwrap();
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        let s = &r.solves[0];
        assert!(s.converged);
        res.push(s.topology.clone().expect("topology report"));
        let _ = std::fs::remove_dir_all(&dir);
    }
    let (oc, mma, vol) = (&res[0], &res[1], &res[2]);
    assert!(
        (mma.objective / oc.objective - 1.0).abs() < 0.05,
        "{oc:?} {mma:?}"
    );
    assert!((mma.fluid_fraction - 0.25).abs() < 5e-3, "{mma:?}");
    assert!((vol.objective / 0.6 - 1.0).abs() < 0.02, "{vol:?}");
    assert!(
        vol.fluid_fraction > 0.18 && vol.fluid_fraction < 0.24,
        "{vol:?}"
    );
    assert!(vol.grey < 0.15, "{vol:?}");
}

/// The 3D bend between two walls (step 30, T1c, D392): the extrusion along
/// z keeps the fluid volume, and its power is not below that of the freeform
/// search, which has more freedom (measured: 3.1 % above). That the design is
/// the same in every layer is the unit test
/// `extrusion_columns_are_constant_and_the_transpose_is_exact`.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn topology_search_of_an_extrusion_costs_power_against_freeform() {
    let mut res = Vec::new();
    for (name, file) in [
        ("t1c_ext", "immersed_topology_bend_extruded.toml"),
        ("t1c_free", "immersed_topology_bend_3d.toml"),
    ] {
        let dir = out(name);
        let r = run(&parse(&text(file)), name, &dir, |_| {}).unwrap();
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        let s = &r.solves[0];
        assert!(s.converged);
        res.push(s.topology.clone().expect("topology report"));
        let _ = std::fs::remove_dir_all(&dir);
    }
    let (ext, free) = (&res[0], &res[1]);
    assert!((ext.fluid_fraction - 0.25).abs() < 5e-3, "{ext:?}");
    assert!((free.fluid_fraction - 0.25).abs() < 5e-3, "{free:?}");
    let ratio = ext.objective / free.objective;
    assert!(ratio > 0.99 && ratio < 1.15, "{ratio}: {ext:?} {free:?}");
}

/// Stokes flow through a simple cubic array of penalised spheres: the drag
/// coefficient F/(6π μ a U) against the series of Hasimoto (1959) and
/// Sangani & Acrivos (1982), 2.152 at c = 0.0335; with K = 0.01 h² 6.2 %
/// high on 16³ cells and 5.5 % on 24³ (3.9 % on the 32³ of the case file).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn stokes_sphere_array_drag_approaches_the_series() {
    let c = 4.0 / 3.0 * std::f64::consts::PI * 0.2f64.powi(3);
    let x = c.cbrt();
    let k =
        1.0 / (1.0 - 1.7601 * x + c - 1.5593 * c * c + 3.9799 * x.powi(8) - 3.0734 * x.powi(10));
    assert!((k - 2.1518).abs() < 1e-3, "{k}");
    let t = text("immersed_stokes_sphere.toml");
    let mut errs = Vec::new();
    for n in [16usize, 24] {
        let h = 1.0 / n as f64;
        let case = t
            .replace("cells = [32, 32, 32]", &format!("cells = [{n}, {n}, {n}]"))
            .replace(
                "permeability = 9.765625e-6",
                &format!("permeability = {:e}", 0.01 * h * h),
            )
            .replace("derived = [\"solid-fraction\"]", "vtkhdf = false");
        let r = run_case(&parse(&case), &format!("sphere{n}"));
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        let s = &r.solves[0];
        assert!(s.converged);
        let u = s.periodic[0].mass_flow; // ρ = 1, L = 1
        let f = s.immersed[0].force[0];
        assert!((f - 1.0).abs() < 1e-5, "the body carries G L³: {f}");
        let kn = f / (6.0 * std::f64::consts::PI * 0.2 * u);
        errs.push(kn / k - 1.0);
    }
    assert!(
        errs[0] > 0.0 && errs[0] < 0.07 && errs[1] < errs[0],
        "{errs:?}"
    );
}

/// The channel of [`channel`] with the two walls cut out of the mesh (L13
/// stage 2, D227): the walls become wall boundaries `lower` and `upper`.
fn cut_channel(ny: usize) -> String {
    channel(ny, 1e-8, "").replace(
        "[immersed]\npermeability = 1e-8\n",
        "[immersed]\nmethod = \"cut\"\n",
    ) + "[boundary.lower]\ntype = \"wall\"\n[boundary.upper]\ntype = \"wall\"\n"
}

/// Plane Poiseuille flow between two cut walls off the cell faces: the
/// cut cells give a sharp wall, the mass flow converges at second order
/// (the penalised walls of the same channel: first order), and the wall
/// forces carry the driving force of the fluid volume exactly.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn cut_poiseuille_converges_at_second_order() {
    let mut err = Vec::new();
    for ny in [16, 32, 64] {
        let r = run_case(&parse(&cut_channel(ny)), &format!("cutpois{ny}"));
        err.push((mass_flow(&r) - EXACT).abs() / EXACT);
    }
    let order = (err[1] / err[2]).log2();
    eprintln!("cut Poiseuille mass flow errors {err:?}, order {order:.2}");
    assert!(err[2] < 0.01, "{err:?}");
    assert!(order > 1.5, "order {order}: {err:?}");
}

#[test]
fn cut_settings_are_refused() {
    let base = cut_channel(8);
    // a cut is not a penalisation: no permeability needed, but the key
    // table needs the method
    assert_eq!(
        refused(&base.replace(
            "method = \"cut\"\n",
            "[immersed.cut]\nmin_volume_fraction = 0.2\n"
        )),
        "IMM101"
    );
    assert_eq!(
        refused(&base.replace(
            "method = \"cut\"\n",
            "method = \"cut\"\n[immersed.cut]\nmin_volume_fraction = 0.95\n"
        )),
        "IMM201"
    );
    // a body kept as a solid region needs the energy equation (the region
    // check comes first: REG001)
    let regions = base.replace(
        "[immersed]",
        "[regions.lower]\nkind = \"solid\"\nzones = [\"lower\"]\nmaterial = \"steel\"\n\n[immersed]",
    );
    assert_eq!(refused(&regions), "REG001");
}

/// K = F/(6π μ a U) of the sphere array (a = 0.2 m, μ = 1 Pa s, ρ = 1,
/// L = 1 m, F = G L³ = 1 N): U is the periodic mass flow.
fn array_drag(r: &FlowReport) -> f64 {
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    let s = &r.solves[0];
    assert!(s.converged);
    1.0 / (6.0 * std::f64::consts::PI * 0.2 * s.periodic[0].mass_flow)
}

/// The series of Hasimoto (1959) and Sangani & Acrivos (1982) at c = 0.0335.
const ARRAY_K: f64 = 2.1518;

/// The STL sphere of the array cut out of the mesh (L13 stage 2, D227):
/// the drag coefficient approaches the series from below at second order
/// (measured −9.0, −3.6, −1.9 and −0.9 % on 16³, 24³, 32³ and 48³; the
/// penalised sphere: +6.2, +5.5, +3.9 %), and the wall carries the
/// driving force G L³ to the error of the cut.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn stl_sphere_array_cut_converges_to_the_series() {
    let t = text("immersed_cut_stl_sphere_array.toml");
    let mut errs = Vec::new();
    for n in [16usize, 24] {
        let case = t
            .replace("cells = [32, 32, 32]", &format!("cells = [{n}, {n}, {n}]"))
            .replace("wall_csv = false", "wall_csv = false\nvtkhdf = false");
        let r = run_case(&parse(&case), &format!("stlsphere{n}"));
        errs.push(array_drag(&r) / ARRAY_K - 1.0);
        let wall = r.solves[0]
            .boundaries
            .iter()
            .find(|b| b.name == "sphere")
            .expect("the wall of the cut body");
        assert!((wall.force[0] - 1.0).abs() < 0.06, "{n}: {:?}", wall.force);
    }
    assert!(errs[0] < 0.0 && errs[1] < 0.0, "{errs:?}");
    assert!(errs[1].abs() < 0.045, "{errs:?}");
    assert!(errs[1].abs() < 0.5 * errs[0].abs(), "{errs:?}");
}

/// The same STL sphere as a penalised body: its solid fractions are the
/// exact cut volumes of the triangles, so the drag is that of the
/// primitive sphere (whose fractions are sampled) to well within the
/// penalisation error.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn penalised_stl_sphere_matches_the_primitive() {
    let t = text("immersed_stokes_sphere.toml")
        .replace("cells = [32, 32, 32]", "cells = [16, 16, 16]")
        .replace("permeability = 9.765625e-6", "permeability = 3.90625e-5")
        .replace("derived = [\"solid-fraction\"]", "vtkhdf = false");
    let stl = t.replace(
        "shape = \"sphere\"\ncentre = [0.5, 0.5, 0.5]\nradius = 0.2\n",
        "shape = \"stl\"\nfile = \"immersed_sphere.stl\"\n",
    );
    assert_ne!(stl, t);
    let kp = array_drag(&run_case(&parse(&t), "penprim"));
    let ks = array_drag(&run_case(&parse(&stl), "penstl"));
    assert!((ks / kp - 1.0).abs() < 0.01, "STL {ks}, primitive {kp}");
    assert!(ks > ARRAY_K, "the penalised wall is too thick: {ks}");
}

#[test]
fn stl_body_settings_are_refused() {
    let base = text("immersed_cut_stl_sphere_array.toml");
    let file = "file = \"immersed_sphere.stl\"\n";
    assert_eq!(refused(&base.replace(file, "")), "IMM101");
    assert_eq!(
        refused(&base.replace(file, &format!("{file}scale = 0.0\n"))),
        "IMM101"
    );
    assert_eq!(
        refused(&base.replace("immersed_sphere.stl", "no_such_body.stl")),
        "CASE006"
    );
    assert_eq!(
        refused(&base.replace(
            "shape = \"stl\"\n",
            "shape = \"sphere\"\ncentre = [0.5, 0.5, 0.5]\nradius = 0.2\n"
        )),
        "IMM101"
    );
    // a file without triangles, or with a corner that is not a number,
    // cannot be read (the reader refuses it before the surface check)
    let dir = out("badstl");
    std::fs::create_dir_all(&dir).unwrap();
    let with = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        refused(&base.replace(
            "immersed_sphere.stl",
            &path.display().to_string().replace('\\', "/"),
        ))
    };
    let empty = with("empty.stl", "solid empty\nendsolid empty\n");
    let nan = with(
        "nan.stl",
        "solid nan\nfacet normal 0 0 1\nouter loop\nvertex nan 0 0\nvertex 1 0 0\n\
         vertex 0 1 0\nendloop\nendfacet\nendsolid nan\n",
    );
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(empty, "CASE006");
    assert_eq!(nan, "CASE006");
}

/// The tilted turbulent plate of `immersed_cut_plate_keps.toml` on cells
/// twice as large (2 mm at the wall, 75 × 65), with and without the sample
/// cell of the wall function (L13 stage 2c): the cut cells along the plate
/// take every fraction, so their own velocities scatter the wall shear
/// stress; the sampled wall function stays close to White's correlation
/// and scatters much less. Returns the mean of C_f/C_f,White − 1 over
/// 0.8 < s < 1.15 and the relative standard deviation of C_f there.
fn cut_plate(sample: bool) -> (f64, f64) {
    let text = text("immersed_cut_plate_keps.toml")
        .replace("cells = [150, 130, 1]", "cells = [75, 115, 1]")
        .replace(
            "{ to = 1.0, cells = 30, ratio = 142.27 }",
            "{ to = 1.0, cells = 15, ratio = 302.14 }",
        )
        .replace("max_iterations = 2000", "max_iterations = 1500")
        .replace("vtkhdf = true", "vtkhdf = false")
        .replace(
            "method = \"cut\"\n",
            &format!("method = \"cut\"\n[immersed.cut]\nwall_sample = {sample}\n"),
        );
    plate_friction(&text, &format!("cutplate{sample}"))
}

/// Runs a case of the tilted plate: the mean of C_f/C_f,White − 1 over
/// 0.8 < s < 1.15 and the relative standard deviation of C_f there.
fn plate_friction(text: &str, name: &str) -> (f64, f64) {
    let case = parse(text);
    let dir = out(name);
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    // the k residual stalls near 1e-3 at the leading edge (the inlet), the
    // skin friction downstream is settled: judged by C_f, not by residuals
    assert!(
        rep.failures.iter().all(|f| f.contains("not converged")),
        "{:?}",
        rep.failures
    );
    if case.immersed.is_layered() {
        // (an ordinary wall: no limitation of the cut)
        let lim = foehncraft_flow::limitations::of_run(&case, &rep);
        assert!(lim.iter().all(|l| l.code != diag::LIM_CUT_WALL), "{lim:?}");
    } else {
        // LIM011: the y+ range of the cut wall
        let lim = foehncraft_flow::limitations::of_run(&case, &rep);
        let y = lim
            .iter()
            .find(|l| l.code == diag::LIM_CUT_WALL)
            .expect("LIM011");
        assert!(
            y.message.contains("`plate`") && y.message.contains("y⁺"),
            "{}",
            y.message
        );
    }
    let csv = std::fs::read_to_string(dir.join("wall_plate.csv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let mut lines = csv.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (cx, cu) = (col("x"), col("u_tau"));
    let cos = 2f64.to_radians().cos();
    let (mut rel, mut cf) = (Vec::new(), Vec::new());
    for l in lines {
        let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect();
        let s = v[cx] / cos;
        if !(0.8..1.15).contains(&s) {
            continue;
        }
        let c = 2.0 * v[cu] * v[cu];
        let white = 0.455 / (0.06 * s / 2e-7f64).ln().powi(2);
        rel.push(c / white - 1.0);
        cf.push(c);
    }
    let n = rel.len() as f64;
    let mean = rel.iter().sum::<f64>() / n;
    let m = cf.iter().sum::<f64>() / n;
    let sd = (cf.iter().map(|c| (c - m) * (c - m)).sum::<f64>() / n).sqrt() / m;
    (mean, sd)
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn cut_plate_wall_function_samples_one_layer_out() {
    let (mean_s, sd_s) = cut_plate(true);
    let (mean_c, sd_c) = cut_plate(false);
    eprintln!(
        "tilted cut plate: sampled C_f {:+.1} % (scatter {:.1} %), cut cell itself {:+.1} % \
         (scatter {:.1} %)",
        100.0 * mean_s,
        100.0 * sd_s,
        100.0 * mean_c,
        100.0 * sd_c
    );
    assert!(mean_s.abs() < 0.08, "{mean_s}");
    assert!(sd_s < 0.6 * sd_c, "{sd_s} {sd_c}");
}

/// The concentric-cylinder case of L13 stage 2d with the conductivity of
/// the solid `ks`, on `levels` (20, 40, 80 cells across).
fn cut_cylinder_cht(ks: f64, extra: &str) -> String {
    text("immersed_cut_cylinder_cht.toml")
        .replace("ks = 90.0", &format!("ks = {ks:?}"))
        .replace("conductivity = 90.0", &format!("conductivity = {ks:?}"))
        .replace("[verification]\n", &format!("[verification]\n{extra}"))
        .replace("[output]\n", "[output]\nvtkhdf = false\n")
}

/// A heated solid cylinder cut out of a box mesh and kept as a solid
/// region (L13 stage 2d, D229): the cut cells of both sides share each cut
/// face, the interface carries the series conductance, and the temperature
/// converges at second order to the concentric-cylinder solution for the
/// conductivity ratios 9 and 900 (measured 2.17 and 1.99 on both); the heat
/// made in the solid leaves through the box walls to round-off (one flux
/// per interface face, so the interface passes the flux unchanged).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn cut_cylinder_cht_converges_at_second_order() {
    // q π R² × depth
    let power = 1000.0 * std::f64::consts::PI * 0.25 * 0.25 * 0.05;
    for ks in [9.0, 900.0] {
        let rep = run_case(
            &parse(&cut_cylinder_cht(ks, "levels = [0, 1, 2]\n")),
            &format!("cutcht{ks}"),
        );
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        let (_, orders) = &rep.scalar_orders[0];
        let l2: Vec<f64> = rep
            .solves
            .iter()
            .map(|s| s.scalars[0].l2.unwrap())
            .collect();
        eprintln!("cut cylinder CHT, k ratio {ks}: L2 {l2:?}, orders {orders:?}");
        for o in orders {
            assert!((1.85..=2.3).contains(o), "k ratio {ks}: orders {orders:?}");
        }
        // measured 0.00464 and 0.00458
        assert!(l2[2] < 0.005, "k ratio {ks}: {l2:?}");
        for s in &rep.solves {
            let e = s.scalars[0].energy.as_ref().unwrap();
            let imbalance = e.source + e.conduction + e.convection;
            assert!(imbalance.abs() < 1e-9 * e.source, "{e:?}");
        }
        let e = rep.solves[2].scalars[0].energy.as_ref().unwrap();
        // the solid volume of the cut: -0.01 % on 80 cells across
        assert!(
            (e.source / power - 1.0).abs() < 1e-3,
            "{} {power}",
            e.source
        );
    }
}

/// A body kept as a solid region must be about two cells thick (owner
/// decision Q4): a pin of 2.4 cells across is refused with IMM205, which
/// points to the thin wall of D189.
#[test]
fn thin_cut_solids_are_refused() {
    let t = cut_cylinder_cht(90.0, "").replace("radius = 0.25", "radius = 0.06");
    assert_eq!(refused(&t), "IMM205");
}

/// Taylor–Couette flow with both cylinders cut out of a plain box mesh
/// (L13 stage 2e): the inner cylinder turns with `omega`, the outer one is
/// an inverted body. The velocity converges at second order to the exact
/// u_θ = A r + B / r, and the torque of the fluid on each cylinder to the
/// exact 4π μ ω r1² r2² L / (r2² − r1²), equal and opposite.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn cut_taylor_couette_converges_with_the_torque() {
    // two levels (44 and 88 cells across); the case file runs three
    let t = text("immersed_cut_taylor_couette.toml")
        .replace("levels = [0, 1, 2]", "levels = [0, 1]")
        .replace("[output]\n", "[output]\nvtkhdf = false\n");
    let rep = run_case(&parse(&t), "cuttc");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let (r1, r2, w, mu, l) = (0.05f64, 0.10f64, 10.0, 5e-4, 0.01);
    let exact = 4.0 * std::f64::consts::PI * mu * w * r1 * r1 * r2 * r2 * l / (r2 * r2 - r1 * r1);
    let torque = |s: &foehncraft_flow::case::Solve, name: &str| {
        s.boundaries
            .iter()
            .find(|b| b.name == name)
            .and_then(|b| b.torque)
            .unwrap()
    };
    let mut err = Vec::new();
    for s in &rep.solves {
        let (ti, to) = (torque(s, "inner"), torque(s, "outer"));
        // the fluid holds the inner cylinder back and drags the outer one
        err.push((-ti / exact - 1.0, to / exact - 1.0));
    }
    eprintln!(
        "cut Taylor-Couette: velocity orders {:?}, torque errors (inner, outer) {err:?}",
        rep.orders
    );
    // measured: order 2.11; torque +5.1 % and +0.97 % (inner), -0.73 % and
    // -0.11 % (outer); 176 cells across: +0.23 %, -0.04 %
    for o in &rep.orders {
        assert!(*o > 1.8, "orders {:?}", rep.orders);
    }
    let (ei, eo) = err[1];
    assert!(ei.abs() < 0.015 && eo.abs() < 0.005, "{err:?}");
    assert!(err[1].0.abs() < 0.3 * err[0].0.abs(), "{err:?}");
}

/// The blown cylinder (L13 stage 2e) on a coarse mesh: the two solids of
/// its ASCII STL file become the boundaries `cylinder-slot` and
/// `cylinder-wall`, the slot covers its arc of the mantle, and the flow it
/// blows in leaves through the outlet (the mass balance closes).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn stl_patches_carry_their_own_conditions() {
    let t = text("immersed_cut_blown_cylinder.toml")
        .replace("cells = [440, 82, 1]", "cells = [220, 41, 1]")
        .replace("[output]\n", "[output]\nvtkhdf = false\n")
        .replace("wall_csv = true", "wall_csv = false");
    let rep = run_case(&parse(&t), "blown");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = &rep.solves[0];
    let b = |n: &str| s.boundaries.iter().find(|b| b.name == n).unwrap();
    // the arc from 45° to 75° of a cylinder of radius 0.05 m, 0.01 m deep
    let arc = 0.05 * std::f64::consts::PI / 6.0 * 0.01;
    let (slot, wall) = (b("cylinder-slot"), b("cylinder-wall"));
    eprintln!(
        "blown cylinder: slot {:.4e} m² (arc {arc:.4e}), wall {:.4e} m², slot flow {:.4e} kg/s",
        slot.area, wall.area, slot.mass_flow
    );
    assert!((slot.area / arc - 1.0).abs() < 0.1, "{} {arc}", slot.area);
    assert!(
        ((slot.area + wall.area) / (2.0 * std::f64::consts::PI * 0.05 * 0.01) - 1.0).abs() < 0.01,
        "{} {}",
        slot.area,
        wall.area
    );
    // into the domain: 0.4 m/s over the slot faces
    assert!((-slot.mass_flow / (0.4 * slot.area) - 1.0).abs() < 1e-9);
    let net: f64 = s.boundaries.iter().map(|b| b.mass_flow).sum();
    assert!(net.abs() < 1e-9 * b("xmax").mass_flow, "net {net}");
}

/// The same body as MurmelCraft's surface file (D589): its patches become
/// the same boundaries with the same conditions, and the flow is the same.
#[cfg(feature = "hdf5")]
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_surface_file_gives_the_flow_of_its_stl() {
    let t = text("immersed_cut_blown_cylinder.toml")
        .replace("cells = [440, 82, 1]", "cells = [110, 21, 1]")
        .replace("[output]\n", "[output]\nvtkhdf = false\n")
        .replace("wall_csv = true", "wall_csv = false");
    let file = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../foehncraft-mesh/tests/data/surface/blown_cylinder.vtkhdf")
        .display()
        .to_string()
        .replace('\\', "/");
    let u = t.replace("immersed_blown_cylinder.stl", &file);
    assert_ne!(t, u);
    let (a, b) = (
        run_case(&parse(&t), "blown_stl"),
        run_case(&parse(&u), "blown_file"),
    );
    let (a, b) = (&a.solves[0].boundaries, &b.solves[0].boundaries);
    assert_eq!(a.len(), b.len());
    for n in ["cylinder-slot", "cylinder-wall", "xmax"] {
        let of = |s: &[foehncraft_flow::case::BoundarySummary]| {
            let b = s.iter().find(|b| b.name == n).unwrap();
            [b.area, b.mass_flow, b.force[0], b.force[1]]
        };
        for (p, q) in of(a).into_iter().zip(of(b)) {
            // (the points of the surface file have more digits)
            assert!((p - q).abs() <= 1e-4 * p.abs() + 1e-12, "{n}: {p} {q}");
        }
    }
}

/// The sphere of the array from a STEP file (D589): read in the unit it
/// states, and the drag of the STL sphere on the same mesh.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_step_sphere_has_the_drag_of_the_stl_sphere() {
    let t = text("immersed_cut_stl_sphere_array.toml")
        .replace("cells = [32, 32, 32]", "cells = [16, 16, 16]")
        .replace("wall_csv = false", "wall_csv = false\nvtkhdf = false");
    let step = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../foehncraft-mesh/tests/data/surface/sphere.step")
        .display()
        .to_string()
        .replace('\\', "/");
    // 10 mm of radius times 20, about the origin
    let u = t
        .replace("case_format = \"0.7\"", "case_format = \"0.8\"")
        .replace("shape = \"stl\"", "shape = \"surface\"\nscale = 20.0")
        .replace("immersed_sphere.stl", &step)
        .replace(
            "upper = [1.0, 1.0, 1.0]",
            "lower = [-0.5, -0.5, -0.5]\nupper = [0.5, 0.5, 0.5]",
        );
    let a = array_drag(&run_case(&parse(&t), "array_stl"));
    let b = array_drag(&run_case(&parse(&u), "array_step"));
    eprintln!("array drag: STL {a}, STEP {b}, series {ARRAY_K}");
    assert!((b / a - 1.0).abs() < 5e-3, "STL {a}, STEP {b}");
}

/// Without `scale` a file without a unit is in millimetres from case format
/// 0.8 and in metres in older files; the names of the body stay `stl` or
/// `surface`.
#[test]
fn the_unit_of_a_surface_follows_the_case_format() {
    let t = text("immersed_cut_stl_sphere_array.toml");
    let old = parse(&t);
    assert_eq!(old.immersed.body[0].scale, Some(1.0));
    let new = parse(&t.replace("case_format = \"0.7\"", "case_format = \"0.8\""));
    assert_eq!(new.immersed.body[0].scale, None);
    assert_eq!(new.immersed.body[0].shape, old.immersed.body[0].shape);
}

#[test]
fn patch_and_motion_settings_are_refused() {
    let tc = text("immersed_cut_taylor_couette.toml");
    // `invert` on an STL body, `patches` on a primitive, `omega` with a
    // penalised body, `omega` and a wall velocity at once
    let stl = text("immersed_cut_blown_cylinder.toml");
    assert_eq!(
        refused(&stl.replace(
            "\npatches = \"solids\"\n",
            "\npatches = \"solids\"\ninvert = true\n"
        )),
        "IMM101"
    );
    assert_eq!(
        refused(&tc.replace(
            "\ninvert = true\n",
            "\ninvert = true\npatches = \"solids\"\n"
        )),
        "IMM101"
    );
    assert_eq!(
        refused(
            &tc.replace("method = \"cut\"", "permeability = 1e-8")
                .replace(
                    "[boundary.inner]\ntype = \"wall\"\n[boundary.outer]\ntype = \"wall\"\n",
                    ""
                )
        ),
        "IMM101"
    );
    assert_eq!(
        refused(&tc.replace(
            "[boundary.inner]\ntype = \"wall\"\n",
            "[boundary.inner]\ntype = \"wall\"\nvelocity = [\"-10 * y\", \"10 * x\", 0.0]\n"
        )),
        "IMM101"
    );
    // a binary file has attribute tags, not solids
    let bin = std::env::temp_dir().join(format!("foehncraft_bin_{}.stl", std::process::id()));
    let tris =
        foehncraft_mesh::format::stl::read(&cases().join("immersed_blown_cylinder.stl")).unwrap();
    std::fs::write(&bin, foehncraft_mesh::format::stl::to_binary(&tris)).unwrap();
    let b = stl.replace(
        "file = \"immersed_blown_cylinder.stl\"",
        &format!("file = {:?}", bin.display().to_string()),
    );
    assert_eq!(refused(&b), "IMM101");
    // ... and two patches may not share a tag
    assert_eq!(
        refused(&b.replace(
            "\npatches = \"solids\"\n",
            "\npatches = { slot = 1, wall = 1 }\n"
        )),
        "IMM101"
    );
    let _ = std::fs::remove_file(&bin);
    // an ASCII file has solids, not attribute tags
    assert_eq!(
        refused(&stl.replace(
            "\npatches = \"solids\"\n",
            "\npatches = { slot = 1, wall = 0 }\n"
        )),
        "IMM101"
    );
    // a body kept as a solid region neither turns nor has patches
    assert_eq!(
        refused(
            &cut_cylinder_cht(90.0, "").replace("radius = 0.25\n", "radius = 0.25\nomega = 1.0\n")
        ),
        "IMM202"
    );
}

/// Heat conduction across hanging-node faces (L13 stage 2f): the
/// manufactured solution on a perturbed box mesh refined twice near a cut
/// body of the fluid's own material converges at second order (measured
/// 2.04 and 1.99 from the cell counts), the refined region the same in
/// metres on every level.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn refined_mms_converges_at_second_order() {
    let t = text("immersed_refine_mms.toml");
    let rep = run_case(&parse(&t), "refmms");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let (_, orders) = &rep.scalar_orders[0];
    eprintln!("refined MMS: orders {orders:?}");
    for o in orders {
        assert!((1.85..2.3).contains(o), "{orders:?}");
    }
    for s in &rep.solves {
        assert!(s.mesh.contains("near-body refinement"), "{}", s.mesh);
        assert!(s.mesh.contains("2:1 balance"), "{}", s.mesh);
    }
    // the refinement is the same on every run
    let again = run_case(&parse(&t), "refmms2");
    for (a, b) in rep.solves.iter().zip(&again.solves) {
        assert_eq!(a.mesh_hash, b.mesh_hash);
    }
}

/// The Schäfer–Turek cylinder on a box mesh graded towards the cylinder:
/// drag, lift and pressure difference in the reference ranges with less
/// than a third of the cells of the uniform D/40 mesh, and no cell split.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn graded_cylinder_reaches_the_reference() {
    let t = text("immersed_graded_cylinder_re20.toml")
        .replace("[output]\n", "[output]\nvtkhdf = false\n");
    let rep = run_case(&parse(&t), "gradcyl");
    // the case fails beyond 5 % of the range midpoint from any range
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = &rep.solves[0];
    let b = s.benchmark.as_ref().unwrap();
    let v: Vec<f64> = b.values.iter().map(|x| x.value).collect();
    eprintln!("graded cylinder: {} cells, C_D, C_L, Δp {v:?}", s.cells);
    assert!(s.cells < 45_000, "{}", s.cells);
    // measured 5.594, 0.01046, 0.1171: C_L in its range, C_D 0.08 % above
    // and Δp 0.06 % below theirs
    assert!(b.values[0].deviation < 0.002, "C_D {}", v[0]);
    assert_eq!(b.values[1].deviation, 0.0, "C_L {}", v[1]);
    assert!(b.values[2].deviation < 0.002, "Δp {}", v[2]);
}

/// The Schäfer–Turek cylinder on a D/10 box mesh refined twice near the
/// cylinder (L13 stage 2f): drag, lift and pressure difference in the
/// reference ranges with a seventh of the cells of the uniform D/40 mesh.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn refined_cylinder_reaches_the_reference() {
    let t = text("immersed_refine_cylinder_re20.toml")
        .replace("[output]\n", "[output]\nvtkhdf = false\n");
    let rep = run_case(&parse(&t), "refcyl");
    // the case fails beyond 5 % of the range midpoint from any range
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let s = &rep.solves[0];
    let b = s.benchmark.as_ref().unwrap();
    let v: Vec<f64> = b.values.iter().map(|x| x.value).collect();
    eprintln!("refined cylinder: {} cells, C_D, C_L, Δp {v:?}", s.cells);
    assert!(s.cells < 25_000, "{}", s.cells);
    // measured 5.593, 0.01063, 0.1171: C_L in its range, C_D 0.06 % above
    // and Δp 0.08 % below theirs
    assert!(b.values[0].deviation < 0.002, "C_D {}", v[0]);
    assert_eq!(b.values[1].deviation, 0.0, "C_L {}", v[1]);
    assert!(b.values[2].deviation < 0.002, "Δp {}", v[2]);
}

#[test]
fn refine_settings_are_refused() {
    let t = text("immersed_refine_mms.toml");
    for (from, to) in [
        ("levels = 2\n", "levels = 0\n"),
        ("levels = 2\n", "levels = 7\n"),
        ("distance = 0.0625\n", "distance = -1.0\n"),
        ("distance = 0.0625\n", "distance = 0.0625\nlayers = 4\n"),
        ("distance = 0.0625\n", "layers = 0.5\n"),
    ] {
        assert_eq!(refused(&t.replace(from, to)), "IMM101", "{to}");
    }
}

/// Taylor–Couette flow with both cylinders in layers of controlled height,
/// the cut half-way into the gap (L13 stage 3): second order as the cut at
/// the wall, but several times more accurate on the same background mesh,
/// in the velocity and in the torque of the inner cylinder.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn layered_taylor_couette_is_closer_than_the_cut() {
    let run = |file: &str, name: &str| {
        let t = text(file)
            .replace("levels = [0, 1, 2]", "levels = [0, 1]")
            .replace("[output]\n", "[output]\nvtkhdf = false\n");
        let rep = run_case(&parse(&t), name);
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        let exact = 2.094_395e-6;
        let torque: Vec<f64> = rep
            .solves
            .iter()
            .map(|s| {
                let b = s.boundaries.iter().find(|b| b.name == "inner").unwrap();
                -b.torque.unwrap() / exact - 1.0
            })
            .collect();
        let velocity: Vec<f64> = rep
            .solves
            .iter()
            .map(|s| s.errors.as_ref().unwrap().l2)
            .collect();
        eprintln!(
            "{name}: velocity {velocity:?}, orders {:?}, torque {torque:?}",
            rep.orders
        );
        (velocity, torque, rep.orders)
    };
    let (cut, cut_t, _) = run("immersed_cut_taylor_couette.toml", "laycut");
    let (lay, lay_t, orders) = run("immersed_layered_taylor_couette.toml", "laytc");
    assert!(orders.iter().all(|o| *o > 1.6), "{orders:?}");
    for i in 0..2 {
        assert!(lay[i] < 0.35 * cut[i], "level {i}: {} {}", lay[i], cut[i]);
        assert!(lay_t[i].abs() < 0.4 * cut_t[i].abs(), "{lay_t:?} {cut_t:?}");
    }
}

/// What the layers do not take: their table without the method, layers in a
/// body that is no solid region, a field body, no first height, a body outside the mesh.
#[test]
fn layer_settings_are_refused() {
    let base = text("immersed_layered_taylor_couette.toml");
    assert_eq!(
        refused(&base.replace("method = \"layered\"", "method = \"cut\"")),
        "IMM101"
    );
    assert_eq!(
        refused(&base.replace("first_height = ", "# first_height = ")),
        "IMM101"
    );
    let away = base.replace(
        "[[immersed.body]]\nname = \"outer\"\nshape = \"cylinder\"\ncentre = [0.0, 0.0, 0.0]\nradius = 0.10\ninvert = true",
        "[[immersed.body]]\nname = \"outer\"\nshape = \"cylinder\"\ncentre = [5.0, 0.0, 0.0]\nradius = 0.10",
    );
    assert_ne!(away, base);
    assert_eq!(refused(&away), "IMM207");
    let field = base.replace(
        "shape = \"cylinder\"\ncentre = [0.0, 0.0, 0.0]\nradius = 0.05\nomega = 10.0",
        "shape = \"field\"\nfraction = 1.0",
    );
    assert_ne!(field, base);
    assert_eq!(refused(&field), "IMM207");
    // y_plus: a height as well, no turbulence, a value below 0, a restart
    let plate = text("immersed_layered_plate_keps.toml");
    let y = |s: &str| plate.replace("first_height = 1e-3", s);
    assert_ne!(y(""), plate);
    for t in [
        y("first_height = 1e-3\ny_plus = 60"),
        y("y_plus = -1"),
        base.replace("first_height = ", "y_plus = 1 # "),
        y("y_plus = 60").replace("[solver]", "[run]\nrestart = \"restart.h5\"\n\n[solver]"),
        y("y_plus = 60") + "\n[time]\nend_time = 1.0\ntime_step = 0.1\n",
    ] {
        assert_eq!(refused(&t), "IMM101", "{t}");
    }
    // layers inside the body without a solid region
    for key in ["solid_first_height = 1e-3", "solid_count = 4"] {
        let t = base.replace("count = 6", &format!("count = 6\n{key}"));
        assert_ne!(t, base);
        assert_eq!(refused(&t), "IMM101", "{key}");
    }
    let contact = text("immersed_layered_contact_transient.toml");
    for (from, to) in [
        ("solid_first_height = 8e-4", "solid_first_height = 0.0"),
        ("solid_count = 6", "solid_count = 0"),
    ] {
        let t = contact.replace(from, to);
        assert_ne!(t, contact);
        assert_eq!(refused(&t), "IMM101", "{to}");
    }
}

/// The heated cylinder of [`cut_cylinder_cht_converges_at_second_order`]
/// with layers around it (L13 stage 3h): the solid cells end on the feet of
/// the layers, the heat made in the solid leaves through the box walls to
/// round-off, and the temperature lies closer to the exact one than with
/// the cut at the wall (measured L2 0.0499 and 0.0161 on 20 and 40 cells
/// across; cut: 0.0802 and 0.0180). The limits stand on the exact solution,
/// so a better or worse cut does not move them.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn layered_cylinder_cht_is_closer_than_the_cut() {
    let cut = cut_cylinder_cht(90.0, "levels = [0, 1]\n");
    let layered = text("immersed_layered_cylinder_cht.toml")
        .replace("[verification]\n", "[verification]\nlevels = [0, 1]\n");
    let l2 = |text: &str, name: &str| -> Vec<f64> {
        let rep = run_case(&parse(text), name);
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        for s in &rep.solves {
            let e = s.scalars[0].energy.as_ref().unwrap();
            let imbalance = e.source + e.conduction + e.convection;
            assert!(imbalance.abs() < 1e-9 * e.source, "{e:?}");
        }
        rep.solves
            .iter()
            .map(|s| s.scalars[0].l2.unwrap())
            .collect()
    };
    let (c, l) = (l2(&cut, "chtcut"), l2(&layered, "chtlay"));
    eprintln!("heated cylinder: cut {c:?}, layers {l:?}");
    assert!(l[0] < 0.055 && l[1] < 0.0175, "{l:?}");
    assert!(l[0] < c[0] && l[1] < c[1], "{c:?} {l:?}");
}

/// Hot plastic in contact with cold water across a wall aslant to the cells
/// (L13 stage 3h): the front is thinner than a cell of the background, and
/// six layers on both sides of the wall follow it. Measured: temperature
/// error 0.228 K (cut at the wall: 1.25 K), heat flow through the wall at
/// most 3.2 % off the exact one during the run (cut: 27 %).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn layers_on_both_sides_follow_a_temperature_front() {
    let case =
        text("immersed_layered_contact_transient.toml").replace("vtkhdf = true", "vtkhdf = false");
    let dir = out("contact");
    let rep = run(&parse(&case), "contact", &dir, |_| {}).unwrap();
    let heat = std::fs::read_to_string(dir.join("heat.csv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let l2 = rep.solves[0].scalars[0].l2.unwrap();
    let mut rows = heat.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = rows.next().unwrap().split(',').collect();
    let at = |name: &str| head.iter().position(|h| *h == name).unwrap();
    let (time, flow) = (at("time"), at("interface-block_heat"));
    // e1 e2 / (e1 + e2) (T1 - T2) / sqrt(π (t + t0)) on the area of the wall
    let (e1, e2) = ((0.2f64 * 2e6).sqrt(), (0.6f64 * 4e6).sqrt());
    let area = 0.1 / 25f64.to_radians().cos() * 0.004;
    let mut most = 0.0f64;
    let mut n = 0;
    for row in rows {
        let v: Vec<f64> = row
            .split(',')
            .map(|x| x.parse().unwrap_or(f64::NAN))
            .collect();
        let exact =
            e1 * e2 / (e1 + e2) * 100.0 * area / (std::f64::consts::PI * (v[time] + 5.0)).sqrt();
        most = most.max((v[flow] / exact - 1.0).abs());
        n += 1;
    }
    eprintln!(
        "contact: L2 {l2:.3} K, heat flow off by at most {:.1} %",
        100.0 * most
    );
    assert!(n > 100, "{n}");
    assert!(l2 < 0.3 && most < 0.045, "{l2} {most}");
}

/// The first height from the y⁺ asked for (stage 3g): on the plate of
/// [`layered_plate_has_a_smooth_skin_friction`] the run finds the height
/// that puts 95 % of the wall at or below y⁺ 60, goes on from its last
/// trial and leaves a case file with that height.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn first_height_follows_from_the_y_plus_asked_for() {
    let case = parse(
        &text("immersed_layered_plate_keps.toml")
            .replace("cells = [150, 130, 1]", "cells = [75, 115, 1]")
            .replace(
                "{ to = 1.0, cells = 30, ratio = 142.27 }",
                "{ to = 1.0, cells = 15, ratio = 302.14 }",
            )
            .replace("first_height = 1e-3", "y_plus = 60")
            .replace("max_iterations = 2000", "max_iterations = 600")
            .replace("vtkhdf = true", "vtkhdf = false"),
    );
    let dir = out("layheight");
    let mut lines = Vec::new();
    let rep = run(&case, "layheight", &dir, |l| lines.push(l.to_string())).unwrap();
    let s = rep.layer_height.as_ref().unwrap();
    let wall = &rep.solves[0].turbulence.as_ref().unwrap().walls;
    let p95 = wall.iter().find(|w| w.boundary == "plate").unwrap().p95;
    eprintln!("{s:?}\nat the end 95 % below {p95}");
    assert!((p95 / 60.0 - 1.0).abs() < 0.2, "{p95}");
    let last = s.looks.last().unwrap();
    assert_eq!(last.first_height, s.first_height);
    assert!((last.p95 / 60.0 - 1.0).abs() <= 0.15, "{last:?}");
    // the case of the run has the height in place of y_plus, and no file of
    // the trials
    let resolved = std::fs::read_to_string(dir.join("case.resolved.toml")).unwrap();
    assert!(!resolved.contains("y_plus"), "{resolved}");
    let again = parse(&resolved);
    let h = again.immersed.layers.unwrap().first_height.unwrap();
    assert!((h / s.first_height - 1.0).abs() < 1e-12);
    assert!(again.run.restart.is_none());
    // the run went on from the last trial, with its table from the start
    if foehncraft_flow::restart::AVAILABLE {
        assert!(lines.iter().any(|l| l.contains("restart from")));
        assert!(!dir.join("first_height/restart.h5").exists());
        let csv = std::fs::read_to_string(dir.join("residuals.csv")).unwrap();
        let first = csv
            .lines()
            .filter(|l| !l.starts_with('#'))
            .nth(1)
            .unwrap()
            .split(',')
            .next()
            .unwrap()
            .parse::<f64>();
        assert_eq!(first, Ok(1.0), "{csv:.300}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Stokes flow through the array of STL spheres on 16 cells across, with
/// layers: the drag coefficient lies within 3 % of the series, where the cut
/// alone is 9 % low.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn layered_sphere_array_comes_closer_to_the_series() {
    let r = run_case(
        &parse(&text("immersed_layered_sphere_array.toml")),
        "laysphere",
    );
    let k = array_drag(&r) / ARRAY_K - 1.0;
    eprintln!("layered sphere array 16³: K {:+.2} %", 100.0 * k);
    assert!(k.abs() < 0.03, "{k}");
}

/// The tilted turbulent plate of [`cut_plate`] with layers, on the coarse
/// mesh of that test: every wall cell has the height asked for, so the skin
/// friction follows White's correlation without the scatter of the cut.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn layered_plate_has_a_smooth_skin_friction() {
    let case = text("immersed_layered_plate_keps.toml")
        .replace("cells = [150, 130, 1]", "cells = [75, 115, 1]")
        .replace(
            "{ to = 1.0, cells = 30, ratio = 142.27 }",
            "{ to = 1.0, cells = 15, ratio = 302.14 }",
        )
        .replace("max_iterations = 2000", "max_iterations = 1500")
        .replace("vtkhdf = true", "vtkhdf = false");
    let (mean, sd) = plate_friction(&case, "layplate");
    eprintln!(
        "tilted layered plate: C_f {:+.1} %, scatter {:.2} %",
        100.0 * mean,
        100.0 * sd
    );
    assert!(mean.abs() < 0.03, "{mean}");
    // (the correlation itself falls by 7 % over the length looked at)
    assert!(sd < 0.03, "{sd}");
}

/// A ball of metal, four coarse cells across, in a turbulent flow: one piece
/// of its wall is so turned that the centres of its two cells lie the wrong
/// way round along the normal of this piece (not along that of the whole
/// wall between them). The resistance of the fluid side was negative there,
/// and the run stopped with MAT005.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn turbulent_heat_through_a_bent_wall_face() {
    let case = parse(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
lower = [-1.0, -1.0, -1.0]
upper = [1.0, 1.0, 1.0]
cells = [6, 6, 6]
[fluid]
density = 1.0
viscosity = 1e-4
specific_heat = 1000.0
conductivity = 0.14
pressure_values = "gauge"
[materials.metal]
kind = "solid"
density = 1000.0
specific_heat = 500.0
conductivity = 10.0
[regions.ball]
kind = "solid"
zones = ["ball"]
material = "metal"
[turbulence]
model = "k-omega-sst"
wall_treatment = "automatic"
[immersed]
method = "layered"
[immersed.layers]
first_height = 0.04
growth = 1.3
count = 3
[[immersed.body]]
name = "ball"
shape = "sphere"
centre = [-0.08, -0.09, -0.1]
radius = 0.55
[energy]
initial = 300.0
[[energy.sources]]
region = "ball"
power = 100.0
[initial]
velocity = [1.0, 0.0, 0.0]
k = 0.0015
omega = 10.0
[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
k = 0.0015
omega = 10.0
[boundary.xmin.energy]
temperature = 300.0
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
[solver]
max_iterations = 100
[solver.energy]
relaxation = 1.0
tolerance = 1e-8
max_iter = 300
[verification]
require_convergence = false
"#,
    );
    let dir = out("bent_wall");
    let rep = run(&case, "bent_wall", &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let t = &rep.solves[0].scalars[0];
    let wall = t
        .boundaries
        .iter()
        .find(|b| b.boundary == "interface-ball")
        .unwrap();
    let heat = wall.heat_flow.unwrap();
    eprintln!(
        "ball: {} W, wall at {} K, {} to {} K",
        heat, wall.mean, t.min, t.max
    );
    // what the source puts in goes through the wall (the inflow has 300 K)
    assert!((heat - 100.0).abs() < 0.1, "{heat}");
    assert!(t.min > 299.0 && wall.mean > 302.0 && t.max < 306.0);
}

/// A fin on a plate, turned against the mesh, in air at rest. The cells in
/// the corner between them have walls on several sides, and their
/// temperature gradient hangs on the face temperatures of all of these.
///
/// With one conductivity everywhere the body cannot be seen: the temperature
/// between a cold and a hot side of the box is linear, on whatever mesh
/// (measured: to 1e-10 K).
/// With metal in air the heat made in the metal leaves through the box. The
/// gradient used to take the face temperatures from its own last value, and
/// in the corner cells it grew 2.7-fold from iteration to iteration.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn heat_round_an_inner_corner() {
    let base = [
        [-0.6, -0.5],
        [0.6, -0.5],
        [0.6, -0.2],
        [0.1, -0.2],
        [0.1, 0.5],
        [-0.1, 0.5],
        [-0.1, -0.2],
        [-0.6, -0.2],
    ];
    let (s, c) = 20f64.to_radians().sin_cos();
    let at = |i: usize, z: f64| {
        let [x, y] = base[i];
        [c * x - s * y, s * x + c * y, z]
    };
    let mut fin = Vec::new();
    for [i, j, k] in [
        [0, 1, 2],
        [0, 2, 3],
        [0, 3, 6],
        [0, 6, 7],
        [3, 4, 5],
        [3, 5, 6],
    ] {
        fin.push([at(i, 0.55), at(j, 0.55), at(k, 0.55)]);
        fin.push([at(i, -0.55), at(k, -0.55), at(j, -0.55)]);
    }
    for i in 0..8 {
        let j = (i + 1) % 8;
        fin.push([at(i, -0.55), at(j, -0.55), at(j, 0.55)]);
        fin.push([at(i, -0.55), at(j, 0.55), at(i, 0.55)]);
    }
    let dir = out("corner");
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("fin.stl");
    std::fs::write(&stl, foehncraft_mesh::format::stl::to_binary(&fin)).unwrap();
    let text = |metal: f64, air: f64, rest: &str| {
        let mut t = format!(
            r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
lower = [-1.0, -1.0, -1.0]
upper = [1.0, 1.0, 1.0]
cells = [20, 20, 20]
[fluid]
density = 1.0
viscosity = 1e-3
specific_heat = 1000.0
conductivity = {air}
pressure_values = "gauge"
[materials.metal]
kind = "solid"
density = 1000.0
specific_heat = 500.0
conductivity = {metal}
[regions.fin]
kind = "solid"
zones = ["fin"]
material = "metal"
[immersed]
method = "layered"
[immersed.layers]
first_height = 0.01
growth = 1.3
count = 5
[[immersed.body]]
name = "fin"
shape = "stl"
file = '{}'
[initial]
velocity = [0.0, 0.0, 0.0]
[solver]
tolerance = 1e-12
max_iterations = 80
[solver.energy]
relaxation = 1.0
tolerance = 1e-12
max_iter = 300
preconditioner = "reduction"
[verification]
require_convergence = false
[boundary.xmin.energy]
temperature = 300.0
[boundary.xmax.energy]
temperature = 400.0
{rest}
"#,
            stl.display()
        );
        for side in ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"] {
            t += &format!("[boundary.{side}]\ntype = \"wall\"\n");
        }
        t
    };
    let linear = text(
        1.0,
        1.0,
        "[energy]\ninitial = 350.0\nexact = \"350 + 50 * x\"",
    );
    let rep = run_case(&parse(&linear), "corner_linear");
    let one = rep.solves[0].scalars[0].l2.unwrap();
    let heated = text(
        200.0,
        0.026,
        "[energy]\ninitial = 350.0\n[[energy.sources]]\nregion = \"fin\"\npower = 1.0",
    );
    let rep = run_case(&parse(&heated), "corner_metal");
    let t = &rep.solves[0].scalars[0];
    let e = t.energy.as_ref().unwrap();
    let left = e.source + e.conduction + e.convection;
    let _ = std::fs::remove_dir_all(&dir);
    eprintln!(
        "corner: linear {one:.1e} K off, metal {:.2} to {:.2} K, {left:.1e} W left",
        t.min, t.max
    );
    assert!(one < 1e-8, "{one}");
    assert!((e.source - 1.0).abs() < 1e-12 && left.abs() < 1e-6, "{e:?}");
    // (nothing is colder than the cold side)
    assert!(t.min > 299.9 && t.max < 450.0, "{} {}", t.min, t.max);
}
