//! Viscosity by shear rate, temperature and pressure (step 41, stage P1,
//! D550): `[materials.<name>.rheology]`,
//! docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_rheology_{name}_{}", std::process::id()))
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn run_text(text: &str, name: &str) -> FlowReport {
    let dir = out(name);
    let rep = run(&parse(text), name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// `a` replaced by `b`; fails when the case does not hold `a`.
fn with(text: &str, a: &str, b: &str) -> String {
    assert!(text.contains(a), "the case holds no `{a}`");
    text.replace(a, b)
}

fn code(text: &str) -> String {
    let e = match FlowCase::from_toml(text, &cases()) {
        Ok(c) => {
            let dir = out("refused");
            let e = run(&c, "refused", &dir, |_| {}).unwrap_err();
            let _ = std::fs::remove_dir_all(&dir);
            e
        }
        Err(e) => e,
    };
    diag::of_error(&e).code.to_string()
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thinning_fluid_takes_its_exact_slit_profile() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let rep = run_text(&t, "slit");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let o = rep.orders[0];
    assert!((1.8..=2.2).contains(&o), "observed order {o}");
    let e = rep.solves[0].errors.as_ref().unwrap();
    assert!(e.l2 < 0.02 && e.pressure_linf < 0.06, "{e:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thickening_fluid_takes_its_exact_slit_profile() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let t = t.replace("index = 0.5", "index = 1.5");
    let rep = run_text(&t, "thick");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let o = rep.orders[0];
    assert!((1.8..=2.2).contains(&o), "observed order {o}");
}

/// The law with n = 1 is a Newtonian fluid: the parabola of
/// poiseuille_hex.toml on the same mesh.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn the_index_one_is_newtonian() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let t = t.replace("index = 0.5", "index = 1.0");
    let law = run_text(&t, "newton");
    let n = with(
        &text("poiseuille_hex.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let plain = run_text(&n, "plain");
    let (a, b) = (
        law.solves[0].errors.as_ref().unwrap(),
        plain.solves[0].errors.as_ref().unwrap(),
    );
    assert!((a.l2 / b.l2 - 1.0).abs() < 0.05, "{a:?} against {b:?}");
}

#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn friction_heats_a_thinning_fluid_as_the_exact_profile() {
    let t = with(
        &text("power_law_slit_heating.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let rep = run_text(&t, "heating");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let (_, o) = &rep.scalar_orders[0];
    assert!((1.8..=2.2).contains(&o[0]), "observed order {o:?}");
}

/// A thick fluid in time: ν Δt/Δx² is above a thousand, where Issa's
/// corrector diverged after forty steps; `auto` is the SIMPLEC form.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_thick_fluid_runs_in_time() {
    let t = with(
        &text("power_law_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let t = with(
        &t,
        "require_convergence = true",
        "require_convergence = false",
    );
    let t = with(&t, "relaxation = 0.97", "relaxation = 1.0");
    let t = t.replace("consistency = 0.1", "consistency = 100.0");
    let t = with(&t, "max = 10.0", "max = 1.0e4");
    let t = format!("{t}\n[time]\nscheme = \"bdf1\"\ntime_step = 0.05\nsteps = 200\n");
    let rep = run_text(&t, "in_time");
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let e = rep.solves[0].errors.as_ref().unwrap();
    assert!(e.l2 < 0.01, "{e:?}");
}

#[test]
fn a_law_refuses_what_it_does_not_have() {
    let t = text("power_law_slit.toml");
    // a second viscosity
    let both = with(
        &t,
        "material = \"thinning\"",
        "material = \"thinning\"\nviscosity = 0.1",
    );
    assert_eq!(code(&both), "RHE001");
    // a key of another law
    let key = with(&t, "max = 10.0", "max = 10.0\nzero_shear = 3.0");
    assert_eq!(code(&key), "RHE001");
    // a turbulence model
    let turb = format!("{t}\n[turbulence]\nmodel = \"k-omega-sst\"\n");
    assert_eq!(code(&turb), "RHE002");
    // the coupled algorithm
    let coupled = with(&t, "[solver]\n", "[solver]\nalgorithm = \"coupled\"\n");
    assert_eq!(code(&coupled), "RHE002");
}

/// The laws that no other case runs, each on the exact profile of
/// `type = "law-slit"`, second order on two meshes.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn every_law_takes_its_exact_slit_profile() {
    let paste = "model = \"herschel_bulkley\"\nyield_stress = 100.0   # Pa\n\
                 consistency = 20.0     # Pa sⁿ\nindex = 0.5\n";
    let t = with(
        &text("paste_slit.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    for (name, law) in [
        ("herschel_bulkley", paste),
        (
            "casson",
            "model = \"casson\"\nyield_stress = 100.0\nplastic_viscosity = 2.0\n",
        ),
        (
            "cross",
            "model = \"cross\"\nzero_shear = 200.0\ncritical_stress = 50.0\n\
             index = 0.3\ninfinite_shear = 2.0\n",
        ),
        (
            "carreau",
            "model = \"carreau_yasuda\"\nzero_shear = 200.0\ntime = 2.0\n\
             index = 0.4\ninfinite_shear = 2.0\ntransition = 1.5\n",
        ),
    ] {
        let rep = run_text(&with(&t, paste, law), name);
        assert!(rep.failures.is_empty(), "{name}: {:?}", rep.failures);
        let o = rep.orders[0];
        assert!((1.7..=2.3).contains(&o), "{name}: observed order {o}");
        let e = rep.solves[0].errors.as_ref().unwrap();
        assert!(e.l2 < 0.02, "{name}: {e:?}");
    }
    // the exact profile of a law needs a law
    let none = with(
        &with(&t, paste, ""),
        "[materials.paste.rheology]",
        "[materials.other]",
    );
    assert!(FlowCase::from_toml(&none, &cases()).is_err());
}

/// A paste slides along both walls of a slit by the law τ = k sᵐ: the exact
/// profile moved on by the speed of the law, second order.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_sliding_paste_takes_its_exact_slit_profile() {
    let t = with(
        &text("paste_slit_slip.toml"),
        "levels = [0, 1, 2]",
        "levels = [0, 1]",
    );
    let law = "consistency = 4564.0        # k (Pa (s/m)ᵐ)\nindex = 0.5                 # m\n";
    // Navier's law and a square law with the same 3 mm/s at 250 Pa, and a
    // slip that carries most of the flow
    for (name, to) in [
        ("slip_root", law),
        ("slip_linear", "friction = 8.3333e4\n"),
        ("slip_square", "consistency = 2.7778e7\nindex = 2.0\n"),
        ("slip_strong", "friction = 2.5e3\n"),
    ] {
        // where the slip carries nearly all of the flow, the error of the
        // coarse meshes is that of their moved points (6e-5; order 1.70)
        let t = if name == "slip_strong" {
            with(&t, "levels = [0, 1]", "levels = [1, 2]")
        } else {
            t.clone()
        };
        let rep = run_text(&with(&t, law, to), name);
        assert!(rep.failures.is_empty(), "{name}: {:?}", rep.failures);
        let o = rep.orders[0];
        assert!((1.7..=2.4).contains(&o), "{name}: observed order {o}");
        let e = rep.solves[0].errors.as_ref().unwrap();
        assert!(e.l2 < 0.02, "{name}: {e:?}");
    }
    assert_eq!(code(&with(&t, law, "consistency = 1.0\n")), "SLP001");
    assert_eq!(code(&with(&t, law, "friction = -1.0\n")), "SLP001");
}

/// A liquid between a wall at rest and one that moves, sliding on both: the
/// stress μ U/(h + 2 b) is exact on any mesh, and the walls' friction and the
/// shear heat the liquid by all the work of the moving wall.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_sliding_liquid_between_moving_walls() {
    let t = with(
        &text("couette_viscous_heating.toml"),
        "levels = [0, 1, 2]",
        "levels = [0]",
    );
    let t = with(&t, "scalar_order = [1.8, 2.2]\n", "");
    let t = with(
        &t,
        "exact = \"T0 + mu_f * U^2 / (2 * k_f) * y * (1 - y)\"\n",
        "",
    );
    let t = with(
        &t,
        "[boundary.ymin.energy]",
        "[boundary.ymin.slip]\nfriction = 0.4\n[boundary.ymin.energy]",
    );
    let t = with(
        &t,
        "[boundary.ymax.energy]",
        "[boundary.ymax.slip]\nfriction = 0.4\n[boundary.ymax.energy]",
    );
    let dir = out("slip_couette");
    let rep = run(&parse(&t), "slip_couette", &dir, |_| {}).unwrap();
    let r = serde_json::to_value(&rep.solves).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    // 0.1 Pa s · 1 m/s over 1 m + 2 · 0.25 m, on 0.2 m²
    let exact = 0.1 / 1.5 * 0.2;
    for b in &rep.solves[0].boundaries {
        let want = match b.name.as_str() {
            "ymin" => exact,
            "ymax" => -exact,
            _ => continue,
        };
        let f = b.force[0];
        assert!((f / want - 1.0).abs() < 1e-6, "{}: {f} N", b.name);
    }
    let heat = &r[0]["scalars"][0]["energy"];
    let source = heat["source"].as_f64().unwrap();
    assert!((source / exact - 1.0).abs() < 1e-6, "heat {source} W");
    assert!(heat["relative"].as_f64().unwrap().abs() < 1e-7, "{heat}");
    let first = r[0]["balance"]["first_law"][0]["relative"].as_f64();
    assert!(first.unwrap().abs() < 1e-6, "first law {first:?}");
}

/// The last row of the column `column` of the table `file` of a run.
fn last(dir: &Path, file: &str, column: &str) -> f64 {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap();
    let row = lines.next_back().unwrap();
    row.split(',').nth(k).unwrap().parse().unwrap()
}

/// A melt of the power law fills a slit under air (stage P2): the front
/// moves with the mean speed, the melt keeps the volume that came in (the
/// walls let the air out, no film stays), and the gate pressure rises with
/// the filled length by the exact gradient (two times, so that the part of
/// the front drops out: -3.3 % on these 8 cells across, -1.4 % on 12,
/// -0.8 % on 16).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_melt_fills_a_slit_at_its_exact_pressure() {
    let t = text("mould_filling_slit.toml");
    let t = with(&t, "cells = [160, 16, 1]", "cells = [80, 8, 1]");
    let (h, depth, u, dt) = (0.002, 0.001, 0.2_f64, 2.0e-4);
    let mut gate = Vec::new();
    for steps in [200_usize, 300] {
        let t = with(&t, "steps = 800 ", &format!("steps = {steps} "));
        let dir = out(&format!("filling_{steps}"));
        let rep = run(&parse(&t), "filling", &dir, |_| {}).unwrap();
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        // 2 mm of melt at the start
        let length = 0.002 + u * dt * steps as f64;
        let volume = last(&dir, "vof.csv", "volume");
        assert!(
            (volume / (length * h * depth) - 1.0).abs() < 1e-6,
            "volume of the melt {volume:.6e} m³ after {steps} steps"
        );
        // (the centre of the last cell that holds melt; cells of 0.5 mm)
        let front = last(&dir, "vof.csv", "x_max");
        assert!(
            (front - length).abs() < 5e-4,
            "front at {front:.5} m after {steps} steps"
        );
        gate.push(
            rep.solves[0]
                .boundaries
                .iter()
                .find(|b| b.name == "xmin")
                .unwrap()
                .mean_pressure,
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
    let (k, n) = (2000.0_f64, 0.5_f64);
    let exact = k * ((2.0 * n + 1.0) / n * u).powf(n) / (h / 2.0).powf(n + 1.0);
    let found = (gate[1] - gate[0]) / (u * dt * 100.0);
    assert!(
        (found / exact - 1.0).abs() < 0.05,
        "pressure gradient {found:.4e} Pa/m, exact {exact:.4e} Pa/m"
    );
}

/// What the law of a phase refuses.
#[test]
fn a_phase_law_refuses_what_it_does_not_have() {
    let t = text("mould_filling_slit.toml");
    let beside = with(
        &t,
        "name = \"melt\"\ndensity = 1000.0",
        "name = \"melt\"\ndensity = 1000.0\nviscosity = 100.0",
    );
    assert_eq!(code(&beside), "RHE001");
    let both = with(
        &t,
        "name = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5",
        "name = \"air\"\ndensity = 1.2\n[vof.phase.rheology]\nmodel = \"power_law\"\n\
         consistency = 1.0\nindex = 0.9",
    );
    assert_eq!(code(&both), "RHE002");
}

/// A column of the table `file` of a run.
fn column(dir: &Path, file: &str, column: &str) -> Vec<f64> {
    let t = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|c| c == column)
        .unwrap();
    lines
        .map(|row| row.split(',').nth(k).unwrap().parse().unwrap())
        .collect()
}

/// Two gates at a given pressure fill a closed slit (stage P2, part two):
/// the walls are open to the air, so the cavity needs no outlet. Each
/// front follows the exact law of a power-law melt that a pressure drives,
/// dx/dt = n/(2n + 1) (h/2)^(1 + 1/n) (Δp/(K x))^(1/n), up to the part of
/// the front itself, which costs less pressure than the same length of
/// developed flow (the front is ahead of the law, by a millimetre here);
/// the melt fills the cavity to the last cell and then stands still.
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn a_given_pressure_fills_a_closed_cavity_and_stops() {
    let t = text("mould_filling_two_gates.toml");
    let t = with(&t, "cells = [160, 16, 1]", "cells = [80, 8, 1]");
    let t = with(&t, "time_step = 2.0e-4", "time_step = 4.0e-4");
    let t = with(&t, "steps = 1000 ", "steps = 550 ");
    let t = with(&t, "fields_every = 250", "fields_every = 550");
    let dir = out("closed");
    let rep = run(&parse(&t), "closed", &dir, |_| {}).unwrap();
    assert!(rep.failures.is_empty(), "{:?}", rep.failures);
    let (length, h, depth, dt) = (0.040_f64, 0.002_f64, 0.001_f64, 4.0e-4_f64);
    let volume = column(&dir, "vof.csv", "volume");
    let _ = std::fs::remove_dir_all(&dir);
    // the law with the ramp of the gate pressure, in steps of a microsecond
    let (k, n, dp) = (2000.0_f64, 0.5_f64, 5.0e5_f64);
    let at = 250;
    let (mut x, mut time) = (0.004_f64, 0.0_f64);
    while time < at as f64 * dt {
        let p = dp * (time / 0.02).min(1.0);
        x += 1e-6 * n / (2.0 * n + 1.0)
            * (h / 2.0).powf(1.0 + 1.0 / n)
            * (p / (k * x)).powf(1.0 / n);
        time += 1e-6;
    }
    let front = volume[at - 1] / (2.0 * h * depth);
    assert!(
        front >= x && front - x < 1.5e-3,
        "front at {front:.5} m after {at} steps, the law gives {x:.5} m"
    );
    let full = *volume.last().unwrap() / (length * h * depth);
    assert!(
        (full - 1.0).abs() < 1e-6,
        "the melt fills {full:.8} of the cavity"
    );
    for b in &rep.solves[0].boundaries {
        assert!(
            b.mass_flow.abs() < 1e-8,
            "{} still lets {:.3e} kg/s through",
            b.name,
            b.mass_flow
        );
    }
}

/// The fields of `derived = ["filling"]` on fill times with a known answer
/// (stage P2, part two): two fronts that run along x and close in on the
/// line y = ½ at 30° each meet at 180° − 2 · 30° = 120°; two fronts that
/// meet head-on meet at 0°, and their meeting plane is the last place to
/// fill.
#[test]
fn fronts_that_meet_leave_their_angle() {
    use foehncraft_mesh::Geometry;
    use foehncraft_mesh::case::{MeshSection, build_mesh};
    let sec: MeshSection = toml::from_str(
        r#"
[generate]
type = "hex"
dimension = 2
upper = [2.1, 1.1, 0.1]
cells = [21, 11, 1]
"#,
    )
    .unwrap();
    let (mesh, _, _) = build_mesh(&sec).unwrap();
    let geo = Geometry::compute(&mesh);
    let x = &geo.cell_centroid;
    let on = |v: f64, at: f64| (v - at).abs() < 1e-9;
    // side by side: the times fall away from the line y = 0.55
    let theta = 30.0_f64.to_radians();
    let t: Vec<f64> = (x.iter())
        .map(|c| 1.0 + c[0] * theta.cos() - (c[1] - 0.55).abs() * theta.sin())
        .collect();
    let (weld, trap) = foehncraft_flow::derived::filling(&mesh, &geo, &t);
    for (c, p) in x.iter().enumerate() {
        let want = if on(p[1], 0.55) { 120.0 } else { 180.0 };
        assert!((weld[c] - want).abs() < 1e-6, "cell at {p:?}: {}", weld[c]);
        // (only the far end of the line fills after all of its neighbours)
        let last = on(p[1], 0.55) && on(p[0], 2.05);
        assert_eq!(trap[c] == 1.0, last, "cell at {p:?}");
    }
    // head-on: the times rise towards the plane x = 1.05 (by whole columns,
    // so that the cells of a column fill at one time to the last digit)
    let t: Vec<f64> = (x.iter())
        .map(|c| 2.0 - 0.1 * ((c[0] - 1.05) / 0.1).round().abs())
        .collect();
    let (weld, trap) = foehncraft_flow::derived::filling(&mesh, &geo, &t);
    for (c, p) in x.iter().enumerate() {
        let met = on(p[0], 1.05);
        let want = if met { 0.0 } else { 180.0 };
        assert!((weld[c] - want).abs() < 1e-6, "cell at {p:?}: {}", weld[c]);
        assert_eq!(trap[c] == 1.0, met, "cell at {p:?}");
    }
    // head-on between two columns: both fill last, at one time up to the
    // rounding of a run, and both are marked (the angle of
    // two opposite directions is only as exact as an arc cosine at -1)
    for noise in [0.0, 1e-14, -1e-14] {
        let t: Vec<f64> = (x.iter())
            .map(|c| {
                let column = (c[0] / 0.1 - 0.5).round();
                2.0 - 0.1 * ((column - 10.5).abs() - 0.5) + if column > 10.5 { noise } else { 0.0 }
            })
            .collect();
        let (weld, trap) = foehncraft_flow::derived::filling(&mesh, &geo, &t);
        for (c, p) in x.iter().enumerate() {
            let met = on(p[0], 1.05) || on(p[0], 1.15);
            let want = if met { 0.0 } else { 180.0 };
            assert!((weld[c] - want).abs() < 1e-4, "cell at {p:?}: {}", weld[c]);
            assert_eq!(trap[c] == 1.0, met, "cell at {p:?}");
        }
    }
    // nothing meets where the melt has not come
    let (weld, trap) = foehncraft_flow::derived::filling(&mesh, &geo, &vec![-1.0; t.len()]);
    assert!(weld.iter().all(|w| *w == 180.0) && trap.iter().all(|a| *a == 0.0));
}

/// A syrup of 88 Pa s pushes a light gas out of a channel with cells thin
/// at the walls, at time steps of many viscous times of these cells: no
/// velocity is much above the 3/2 of the mean that the developed flow has.
/// The cells beside the front used to run ahead, light with gas and yet
/// held by the syrup around them: the gas to 4.2 m/s in the first case,
/// the syrup to 2.1 m/s in the second one (the pressure correction knew no
/// friction there, and a face beside the front took that of the gas).
#[test]
#[cfg_attr(debug_assertions, ignore = "release builds only (CI runs it)")]
fn no_cell_beside_the_front_runs_ahead_of_a_thick_liquid() {
    for (width, cells, ratio, dt) in [
        (0.02, [24, 32], 0.03, 5.0e-4),
        (0.05, [24, 24], 0.02, 4.0e-3),
    ] {
        let t = format!(
            r#"case_format = "0.8"
[mesh.generate]
type = "hex"
dimension = 2
lower = [0.0, 0.0, 0.0]
upper = [{width:?}, {height:?}, 0.01]
cells = [{nx}, {ny}, 1]
[mesh.generate.grading.x]
ratio = {ratio:?}
symmetric = true
[fluid]
pressure_values = "gauge"
density = 12.0
viscosity = 1.0e-3
[gravity]
vector = [0.0, -9.81, 0.0]
[vof]
scheme = "thinc"
[[vof.phase]]
name = "syrup"
density = 1400.0
[vof.phase.rheology]
model = "power_law"
index = 1.0
consistency = 88.0
[[vof.phase]]
name = "gas"
density = 12.0
viscosity = 1.0e-3
[[vof.region]]
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [1.0, {level:?}, 1.0]
[vof.inflow]
ymin = 1.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "velocity-inlet"
velocity = [0.0, 1.0, 0.0]
[boundary.ymax]
type = "static-pressure-outlet"
pressure = 0.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[initial]
potential_flow = true
[solver]
algorithm = "piso"
outer_iterations = 3
corrector = "simplec"
multigrid_refresh = "full"
[time]
scheme = "bdf1"
time_step = {dt:?}
steps = 4
[[monitor]]
name = "fastest"
quantity = "volume_max"
field = "speed"
[verification]
require_convergence = false
"#,
            height = 2.0 * width,
            level = 0.8 * width,
            nx = cells[0],
            ny = cells[1],
        );
        let dir = out("beside_the_front");
        run(&parse(&t), "beside_the_front", &dir, |_| {}).unwrap();
        let fastest = column(&dir, "monitors.csv", "fastest");
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(fastest.len(), 4);
        assert!(fastest.iter().all(|&u| u < 1.55), "{width} m: {fastest:?}");
    }
}
