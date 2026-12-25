//! The two-fluid (Euler–Euler) model (L3, stage MP3, D352 to D356): the
//! drag balance of a uniform bubble column, the convergence the partial
//! elimination of the drag gives, and the refusals.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_twofluid_{name}_{}", std::process::id()))
}

/// The columns of a csv file of the run (comment lines skipped).
fn table(path: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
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
                .map(|v| v.parse::<f64>().unwrap_or(f64::NAN))
                .collect()
        })
        .collect();
    (head, rows)
}

/// Air bubbles of 4 mm rise with water in a uniform column: the slip is
/// the drag balance U_T √(1 − α) of the Ishii–Zuber distorted regime,
/// U_T = √2 (g Δρ σ)^¼/√ρ_l; the gas fraction is the inflow's j_G over
/// the gas speed; the steps converge in a few outer iterations.
#[test]
fn bubble_column_drag_balance() {
    let text = std::fs::read_to_string(cases().join("two_fluid_column.toml")).unwrap();
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("column");
    run(&case, "column", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("line_axis.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (cy, cv, ca, cg) = (col("y"), col("v"), col("alpha_gas"), col("v_gas"));
    let (rho_l, rho_g, sigma, g) = (998.2_f64, 1.2_f64, 0.072_f64, 9.81_f64);
    let ut = 2.0_f64.sqrt() * (g * (rho_l - rho_g) * sigma).powf(0.25) / rho_l.sqrt();
    // the column, filled after 0.28 s (the front rises at 0.72 m/s)
    let mut n = 0;
    for r in rows.iter().filter(|r| r[cy] > 0.02 && r[cy] < 0.18) {
        let a = r[ca];
        let slip = r[cg] - r[cv];
        let exact = ut * (1.0 - a).sqrt();
        assert!(
            (slip - exact).abs() < 2e-3 * exact,
            "y {:.3}: slip {slip:.5} against {exact:.5} (alpha {a:.4})",
            r[cy]
        );
        // α = j_G/u_g with j_G = 0.05 (0.5 + U_T) of the inflow
        let ag = 0.05 * (0.5 + ut) / r[cg];
        assert!(
            (a - ag).abs() < 0.01 * ag,
            "alpha {a:.5} against j_G/u_g {ag:.5}"
        );
        n += 1;
    }
    assert!(n > 20, "too few points in the filled column ({n})");
    let (head, rows) = table(&dir.join("history.csv"));
    let outer = head.iter().position(|h| h == "outer").unwrap();
    let last = rows.last().unwrap();
    assert!(
        last[outer] <= 3.0,
        "the steps take {} outer iterations",
        last[outer]
    );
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
fn refusals() {
    // (the line ends of a Windows checkout are CRLF; the edits below
    // match LF)
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    // steady runs, BDF2 and an adaptive step are not supported
    let steady = base.replace(
        "[time]\nscheme = \"bdf1\"\ntime_step = 2.0e-3\nsteps = 200\n",
        "",
    );
    assert_eq!(refused(&steady), "TWF002");
    let bdf2 = base.replace("scheme = \"bdf1\"", "scheme = \"bdf2\"");
    assert_eq!(refused(&bdf2), "TWF002");
    // a gas without a size, and a lift constant without its coefficient
    let no_d = base.replace("diameter = 4.0e-3\n", "diameter = 0.0\n");
    assert_eq!(refused(&no_d), "TWF001");
    let cl = base.replace("lift = \"none\"", "lift = \"constant\"");
    assert_eq!(refused(&cl), "TWF001");
    // with the volume of fluid
    let vof = format!(
        "{base}\n[vof]\n[[vof.phase]]\nname = \"a\"\ndensity = 1.0\nviscosity = 1.0\n[[vof.phase]]\nname = \"b\"\ndensity = 1.0\nviscosity = 1.0\n"
    );
    assert_eq!(refused(&vof), "TWF002");
}

/// The column of `two_fluid_column.toml` with its gas written as phases
/// (`phases`: name, share of the inflow fraction).
fn column_with_phases(phases: &[(&str, f64)]) -> String {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let from = "[two_fluid.gas]\nname = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5\ndiameter = 4.0e-3\n[two_fluid.inflow.ymin]\nalpha = 0.05\n";
    assert!(base.contains(from), "the column case file changed");
    let mut to = String::new();
    for (name, share) in phases {
        to.push_str(&format!(
            "[[two_fluid.phase]]\nname = \"{name}\"\ndensity = 1.2\nviscosity = 1.8e-5\ndiameter = 4.0e-3\n[two_fluid.phase.inflow.ymin]\nalpha = {}\n",
            0.05 * share
        ));
    }
    base.replace(from, &to)
}

/// The text of the file `name` of a run of `text`.
fn run_file(text: &str, tag: &str, name: &str) -> String {
    let case = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = out(tag);
    run(&case, tag, &dir, |_| {}).unwrap();
    std::fs::read_to_string(dir.join(name))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n")
}

/// One dispersed phase written as `[[two_fluid.phase]]` is the shorthand
/// `[two_fluid.gas]` bit for bit (MP5, D380): the same rows of the run
/// table, the profile line and the run's balances.
#[test]
fn one_listed_phase_is_the_shorthand() {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let one = column_with_phases(&[("air", 1.0)]);
    for name in ["two_fluid.csv", "line_axis.csv", "history.csv"] {
        let a = run_file(&base, "short", name);
        let b = run_file(&one, "listed", name);
        // (the phase fraction columns of the listed form are the same
        // numbers; every row of the shorthand's file is the listed one)
        assert_eq!(a, b, "{name} differs");
    }
}

/// Two identical phases with half the fraction each behave as one phase
/// of the whole fraction: the drag of each is proportional to its own
/// fraction with the swarm of the total, so the slip, the total fraction
/// and the gas volume of the column are those of the single phase.
#[test]
fn identical_phases_equal_one() {
    let one = column_with_phases(&[("air", 1.0)]);
    let two = column_with_phases(&[("a", 0.5), ("b", 0.5)]);
    let table_of = |text: &str, tag: &str| {
        let case = FlowCase::from_toml(text, &cases()).unwrap();
        let dir = out(tag);
        run(&case, tag, &dir, |_| {}).unwrap();
        (
            table(&dir.join("line_axis.csv")),
            table(&dir.join("two_fluid.csv")),
        )
    };
    let ((h1, r1), (c1, t1)) = table_of(&one, "id_one");
    let ((h2, r2), (c2, t2)) = table_of(&two, "id_two");
    let col = |h: &[String], n: &str| h.iter().position(|x| x == n).unwrap();
    let (a1, v1, g1) = (col(&h1, "alpha_gas"), col(&h1, "v"), col(&h1, "v_gas"));
    let (a2, v2, ga, gb) = (
        col(&h2, "alpha_gas"),
        col(&h2, "v"),
        col(&h2, "a_velocity_y"),
        col(&h2, "b_velocity_y"),
    );
    assert_eq!(r1.len(), r2.len());
    for (x, y) in r1.iter().zip(&r2) {
        assert!((x[a1] - y[a2]).abs() < 1e-3 * x[a1].max(1e-3), "alpha");
        assert!((x[g1] - x[v1] - (y[ga] - y[v2])).abs() < 2e-3, "slip a");
        assert!((y[ga] - y[gb]).abs() < 1e-6, "the phases move differently");
    }
    let vol = |h: &[String], t: &[Vec<f64>]| {
        t.last().unwrap()[h.iter().position(|x| x == "volume").unwrap()]
    };
    let (va, vb) = (vol(&c1, &t1), vol(&c2, &t2));
    assert!((va - vb).abs() < 2e-3 * va, "volume {va} against {vb}");
    // the remainder form holds: α_l advected with its own flux adds up
    let e = c2.iter().position(|x| x == "alpha_sum_error").unwrap();
    assert!(t2.iter().all(|r| r[e] < 2e-2), "the sum check");
}

/// Air bubbles and oil droplets in water (MP5): each phase has its own
/// slip, the drag of each balances its own buoyancy less the pressure
/// gradient the mixture carries, K_k u_k = α_k g (Δρ_k − Σ_j α_j Δρ_j).
#[test]
fn three_phase_column_drag_balance() {
    use foehncraft_flow::twofluid::TwoFluid;
    use foehncraft_kernels::twofluid::drag_k_swarm;
    let text = std::fs::read_to_string(cases().join("two_fluid_column_three_phase.toml")).unwrap();
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("three");
    run(&case, "three", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("line_axis.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (cy, cv, ct) = (col("y"), col("v"), col("alpha_gas"));
    let kcs = TwoFluid::constants_all(&case).unwrap();
    let names = ["air", "oil"];
    let g = 9.81;
    let mut n = 0;
    for r in rows.iter().filter(|r| r[cy] > 0.09 && r[cy] < 0.17) {
        let at = r[ct];
        let a: Vec<f64> = names
            .iter()
            .map(|m| r[col(&format!("alpha_{m}"))])
            .collect();
        let buoy: f64 = a
            .iter()
            .zip(&kcs)
            .map(|(a, c)| a * (c.rho_l - c.rho_g))
            .sum::<f64>()
            * g;
        for (i, m) in names.iter().enumerate() {
            let slip = r[col(&format!("{m}_velocity_y"))] - r[cv];
            let c = &kcs[i];
            let k = drag_k_swarm(c, a[i], at, slip.abs(), c.d);
            let want = a[i] * ((c.rho_l - c.rho_g) * g - buoy);
            assert!(
                (k * slip - want).abs() < 3e-3 * want,
                "y {:.3} {m}: K u {:.5} against {want:.5} (alpha {:?})",
                r[cy],
                k * slip,
                a
            );
        }
        n += 1;
    }
    assert!(n > 8, "too few points in the filled column ({n})");
    let (head, rows) = table(&dir.join("two_fluid.csv"));
    let e = head.iter().position(|h| h == "alpha_sum_error").unwrap();
    assert!(rows.iter().all(|r| r[e] < 2e-2), "the sum check");
    let (head, rows) = table(&dir.join("history.csv"));
    let outer = head.iter().position(|h| h == "outer").unwrap();
    assert!(rows.last().unwrap()[outer] <= 4.0);
}

/// The settings that several phases do not work with (MP5).
#[test]
fn phase_refusals() {
    let two = column_with_phases(&[("a", 0.5), ("b", 0.5)]);
    // both forms
    let both = two.replace(
        "[boundary.ymin]\n",
        "[two_fluid.gas]\nname = \"x\"\ndensity = 1.2\nviscosity = 1.8e-5\ndiameter = 4.0e-3\n\n[boundary.ymin]\n",
    );
    assert_eq!(refused(&both), "TWF001");
    // the same name twice, and a name that cannot be a column
    assert_eq!(
        refused(&two.replace("name = \"b\"", "name = \"a\"")),
        "TWF001"
    );
    assert_eq!(
        refused(&two.replace("name = \"b\"", "name = \"b b\"")),
        "TWF001"
    );
    // the fractions fill the channel
    assert_eq!(
        refused(&two.replace("alpha = 0.025", "alpha = 0.6")),
        "TWF001"
    );
    // more phases than the device eliminates
    let mut many = column_with_phases(&[("p0", 0.1)]);
    for i in 1..=8 {
        many.push_str(&format!(
            "\n[[two_fluid.phase]]\nname = \"p{i}\"\ndensity = 1.2\nviscosity = 1.8e-5\ndiameter = 4.0e-3\n"
        ));
    }
    assert_eq!(refused(&many), "TWF001");
}

/// The Bartolomei B-7 tube (MP4) cut to 0.3 m on a coarse mesh, with the
/// liquid entering 15 K below saturation so that it boils at once.
fn boiling_case() -> String {
    let mut text = std::fs::read_to_string(cases().join("boiling_pipe_bartolomei_b7.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    for (from, to) in [
        ("upper = [1.5, 0.006, 0.001]", "upper = [0.3, 0.006, 0.001]"),
        ("cells = [300, 12, 1]", "cells = [30, 12, 1]"),
        ("xmin = 466.0", "xmin = 542.4"),
        ("steps = 4000", "steps = 120"),
        ("fields_every = 1000", "fields_every = 120"),
    ] {
        assert!(
            text.contains(from),
            "the B-7 case file no longer has `{from}`"
        );
        text = text.replace(from, to);
    }
    text
}

/// Wall boiling (L3, stage MP4, D357 to D359): the heat the walls take is
/// the prescribed flux, part of it makes vapour at the wall, the wall stays
/// a few kelvin above saturation, and the run's volume account of both
/// phases with the vapour made closes (the run's own check, RUN007).
#[test]
fn wall_boiling_heats_and_makes_vapour() {
    let text = boiling_case();
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("boiling");
    run(&case, "boiling", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("two_fluid.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let last = rows.last().unwrap();
    // the wall of the 2° wedge: r θ L
    let area = 0.006 * 2.0_f64.to_radians() * 0.3;
    let q = last[col("wall_heat")];
    assert!(
        (q - 1.13e6 * area).abs() < 1e-3 * 1.13e6 * area,
        "wall heat {q} W against {} W",
        1.13e6 * area
    );
    let qe = last[col("wall_evaporation_heat")];
    assert!(qe > 0.0 && qe < q, "evaporation {qe} W of {q} W");
    assert!(last[col("wall_vapour")] > 0.0);
    let t_sat = 557.42;
    let tw = last[col("max_wall_temperature")];
    assert!(
        tw > t_sat && tw < t_sat + 30.0,
        "wall temperature {tw} K (T_sat {t_sat} K)"
    );
    assert!(last[col("volume")] > 0.0, "no vapour in the tube");
    for n in ["energy_iterations_liquid", "energy_iterations_vapour"] {
        assert!(last[col(n)] < 100.0, "{n} = {}", last[col(n)]);
    }
}

#[test]
fn boiling_refusals() {
    let base = boiling_case();
    // without k for the wall functions
    let laminar = base.replace("model = \"k-omega-sst\"", "model = \"laminar\"");
    assert_eq!(refused(&laminar), "TWF001");
    // a heat flux on a boundary that is not a wall
    let inlet = base.replace(
        "[two_fluid.boiling.heat_flux]\nymax",
        "[two_fluid.boiling.heat_flux]\nxmin",
    );
    assert_eq!(refused(&inlet), "TWF001");
    // a vapour that is not saturated steam at the pressure
    let light = base.replace("density = 35.5932", "density = 30.0");
    assert_eq!(refused(&light), "TWF001");
    // with [energy] as well
    let energy = format!("{base}\n[energy]\ninitial = 500.0\n");
    assert_eq!(refused(&energy), "TWF002");
    // with a second dispersed phase (MP5): the boiling has one
    let listed = base.replace(
        "[two_fluid.gas]\nname = \"steam\"\n",
        "[[two_fluid.phase]]\nname = \"steam\"\n",
    );
    let second = listed.replace(
        "\n[two_fluid.boiling]\npressure",
        "\n[[two_fluid.phase]]\nname = \"b\"\ndensity = 35.5932\nviscosity = 2.0e-5\ndiameter = 1.0e-3\n\n[two_fluid.boiling]\npressure",
    );
    assert_ne!(second, listed);
    assert_eq!(refused(&second), "TWF002");
}

/// The three-phase column with a setting added under `[two_fluid]`.
fn three_phase_with(setting: &str) -> String {
    let base = std::fs::read_to_string(cases().join("two_fluid_column_three_phase.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let from = "[two_fluid]\nsurface_tension = 0.072\n";
    assert!(base.contains(from), "the three-phase case file changed");
    base.replace(from, &format!("{from}{setting}\n"))
}

/// The bounded transport (MP5a): all phases move in the mixture form, so
/// the fractions keep the sum 1 (the check is the volume defect of the
/// mixture flux, the tolerance of the pressure solution, far below the
/// 0.02 of the upwind transport), and the drag balance of the three-phase
/// column holds as with the upwind transport; the first-order mixture form
/// keeps the sum as well.
#[test]
fn bounded_transport_keeps_the_sum() {
    use foehncraft_flow::twofluid::TwoFluid;
    use foehncraft_kernels::twofluid::drag_k_swarm;
    for (mode, tag) in [("bounded", "bnd"), ("bounded-upwind", "bndup")] {
        let text = three_phase_with(&format!("transport = \"{mode}\""));
        let case = FlowCase::from_toml(&text, &cases()).unwrap();
        let dir = out(tag);
        run(&case, tag, &dir, |_| {}).unwrap();
        let (head, rows) = table(&dir.join("two_fluid.csv"));
        let e = head.iter().position(|h| h == "alpha_sum_error").unwrap();
        // (the first step starts from fluxes no pressure solution made)
        let worst = rows[1..].iter().map(|r| r[e]).fold(0.0, f64::max);
        assert!(worst < 1e-6, "{mode}: the sum check {worst:.3e}");
        println!("{mode}: sum check {worst:.1e}");
        let c = head.iter().position(|h| h == "sum_clipped").unwrap();
        assert_eq!(rows.last().unwrap()[c], 0.0, "{mode}: volume was clipped");
        let (head, rows) = table(&dir.join("line_axis.csv"));
        let col = |n: &str| head.iter().position(|h| h == n).unwrap();
        let (cy, cv, ct) = (col("y"), col("v"), col("alpha_gas"));
        let kcs = TwoFluid::constants_all(&case).unwrap();
        let names = ["air", "oil"];
        let g = 9.81;
        let mut n = 0;
        for r in rows.iter().filter(|r| r[cy] > 0.09 && r[cy] < 0.17) {
            let at = r[ct];
            let a: Vec<f64> = names
                .iter()
                .map(|m| r[col(&format!("alpha_{m}"))])
                .collect();
            let buoy: f64 = a
                .iter()
                .zip(&kcs)
                .map(|(a, c)| a * (c.rho_l - c.rho_g))
                .sum::<f64>()
                * g;
            for (i, m) in names.iter().enumerate() {
                let slip = r[col(&format!("{m}_velocity_y"))] - r[cv];
                let c = &kcs[i];
                let k = drag_k_swarm(c, a[i], at, slip.abs(), c.d);
                let want = a[i] * ((c.rho_l - c.rho_g) * g - buoy);
                assert!(
                    (k * slip - want).abs() < 3e-3 * want,
                    "{mode} y {:.3} {m}: K u {:.5} against {want:.5}",
                    r[cy],
                    k * slip
                );
            }
            n += 1;
        }
        assert!(n > 8, "too few points in the filled column ({n})");
    }
}

/// The gas front that rises through the column is sharper with the
/// second-order transport: fewer rows of the axis line lie between 10 %
/// and 90 % of the fraction behind the front, and no row exceeds it by
/// more than 2 %.
#[test]
fn bounded_transport_sharpens_the_front() {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace("steps = 200", "steps = 60");
    let front = |text: &str, tag: &str| -> (usize, f64) {
        let case = FlowCase::from_toml(text, &cases()).unwrap();
        let dir = out(tag);
        run(&case, tag, &dir, |_| {}).unwrap();
        let (head, rows) = table(&dir.join("line_axis.csv"));
        let a = head.iter().position(|h| h == "alpha_gas").unwrap();
        let top = rows.iter().map(|r| r[a]).fold(0.0, f64::max);
        let behind = 0.0504;
        let n = rows
            .iter()
            .filter(|r| r[a] > 0.1 * behind && r[a] < 0.9 * behind)
            .count();
        (n, top / behind)
    };
    let (up, _) = front(&base, "front_up");
    let bounded = base.replace("[two_fluid]\n", "[two_fluid]\ntransport = \"bounded\"\n");
    assert!(
        bounded.contains("transport"),
        "the column case file changed"
    );
    let (vl, top) = front(&bounded, "front_vl");
    println!("front: {vl} rows bounded, {up} rows upwind, peak {top:.4}");
    assert!(vl * 3 <= up * 2, "rows in the front: {vl} against {up}");
    assert!(top < 1.02, "overshoot behind the front: {top}");
}

/// The virtual mass (MP5a). (a) With it the bubbles start with the
/// liquid, at rest against it: with the drag still at its small Stokes
/// value, the slip of the first short step is the acceleration of the
/// pair times Δt, a_g = Δρ g/(ρ_g + ρ_l α_g/α_l + C_VM ρ_l/α_l) and slip
/// a_g/α_l, for two coefficients. (b) The steady drag balance of the
/// column is unchanged.
#[test]
fn virtual_mass_slows_the_start_only() {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let start = |cvm: f64, tag: &str| -> f64 {
        let text = base
            .replace(
                "[two_fluid]\n",
                &format!("[two_fluid]\ninitial = 0.05\nvirtual_mass = {cvm}\n"),
            )
            // (the gas enters at the liquid's speed, or the larger volume
            // flux of the inlet would push the whole column in the first step)
            .replace(
                "[two_fluid.inflow.ymin]\nalpha = 0.05\n",
                "[two_fluid.inflow.ymin]\nalpha = 0.05\nvelocity = [0.0, 0.5, 0.0]\n",
            )
            .replace(
                "time_step = 2.0e-3\nsteps = 200",
                "time_step = 1.0e-4\nsteps = 1",
            )
            .replace("outer_iterations = 10", "outer_iterations = 60")
            .replace("outer_tolerance = 1.0e-6", "outer_tolerance = 1.0e-10");
        assert!(text.contains("steps = 1\n") && text.contains("initial = 0.05"));
        assert!(
            text.contains("velocity = [0.0, 0.5, 0.0]\n[boundary")
                || text.matches("velocity = [0.0, 0.5, 0.0]").count() >= 3
        );
        let case = FlowCase::from_toml(&text, &cases()).unwrap();
        let dir = out(tag);
        run(&case, tag, &dir, |_| {}).unwrap();
        let (head, rows) = table(&dir.join("line_axis.csv"));
        let col = |n: &str| head.iter().position(|h| h == n).unwrap();
        let (cy, cv, cg) = (col("y"), col("v"), col("v_gas"));
        let mid: Vec<f64> = rows
            .iter()
            .filter(|r| r[cy] > 0.06 && r[cy] < 0.14)
            .map(|r| r[cg] - r[cv])
            .collect();
        mid.iter().sum::<f64>() / mid.len() as f64
    };
    let (rho_l, rho_g, g, a) = (998.2_f64, 1.2_f64, 9.81_f64, 0.05_f64);
    let al = 1.0 - a;
    let slip =
        |cvm: f64| (rho_l - rho_g) * g / (rho_g + rho_l * a / al + cvm * rho_l / al) / al * 1e-4;
    for (cvm, tag) in [(0.5, "vm_half"), (2.0, "vm_two")] {
        let s = start(cvm, tag);
        println!(
            "start: C_VM {cvm}: slip {s:.4e} m/s, exact {:.4e}",
            slip(cvm)
        );
        assert!(
            (s - slip(cvm)).abs() < 0.03 * slip(cvm),
            "C_VM {cvm}: slip {s:.5e} against {:.5e}",
            slip(cvm)
        );
    }
    // (b) the steady column
    let text = base.replace("[two_fluid]\n", "[two_fluid]\nvirtual_mass = 0.5\n");
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("vm_column");
    run(&case, "vm_column", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("line_axis.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (cy, cv, ca, cg) = (col("y"), col("v"), col("alpha_gas"), col("v_gas"));
    let ut = 2.0_f64.sqrt() * (g * (rho_l - rho_g) * 0.072).powf(0.25) / rho_l.sqrt();
    let mut n = 0;
    for r in rows.iter().filter(|r| r[cy] > 0.02 && r[cy] < 0.18) {
        let exact = ut * (1.0 - r[ca]).sqrt();
        let s = r[cg] - r[cv];
        assert!(
            (s - exact).abs() < 2e-3 * exact,
            "slip {s:.5} against {exact:.5}"
        );
        n += 1;
    }
    assert!(n > 20);
}

/// A restart (MP5a): the three-phase column with the bounded transport
/// and the virtual mass, run in one piece and run in two with a restart
/// file between them, gives the same profile and the same totals.
#[test]
fn restart_continues_a_two_fluid_run() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let text =
        three_phase_with("transport = \"bounded\"\nvirtual_mass = 0.5").replace("\r\n", "\n");
    let steps = |n: usize| -> FlowCase {
        let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
        c.time.as_mut().unwrap().steps = Some(n);
        c
    };
    let whole = out("rs_whole");
    run(&steps(60), "rs_whole", &whole, |_| {}).unwrap();
    let mut first = steps(30);
    first.run.restart_final = true;
    let a = out("rs_a");
    run(&first, "rs_a", &a, |_| {}).unwrap();
    let mut second = steps(60);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("rs_b");
    run(&second, "rs_b", &b, |_| {}).unwrap();
    let (h1, r1) = table(&whole.join("line_axis.csv"));
    let (h2, r2) = table(&b.join("line_axis.csv"));
    assert_eq!(h1, h2);
    let mut worst: f64 = 0.0;
    for (x, y) in r1.iter().zip(&r2) {
        for (p, q) in x.iter().zip(y) {
            worst = worst.max((p - q).abs());
        }
    }
    println!("restart: profiles differ by {worst:.1e}");
    assert!(worst < 1e-9, "the profiles differ by {worst:.3e}");
    let (h1, t1) = table(&whole.join("two_fluid.csv"));
    let (_, t2) = table(&b.join("two_fluid.csv"));
    let (x, y) = (t1.last().unwrap(), t2.last().unwrap());
    for name in ["volume", "volume_out", "volume_air", "volume_oil"] {
        let c = h1.iter().position(|h| h == name).unwrap();
        assert!(
            (x[c] - y[c]).abs() < 1e-12 + 1e-9 * x[c].abs(),
            "{name}: {} against {}",
            x[c],
            y[c]
        );
    }
    // a file of a run without the model is refused
    let mut wrong = steps(60);
    wrong.two_fluid.phase.pop();
    wrong.run.restart = Some(a.join("restart.h5"));
    let e = run(&wrong, "rs_wrong", &out("rs_wrong"), |_| {}).unwrap_err();
    assert_eq!(diag::of_error(&e).code.to_string(), "TWF003");
}

/// The value of column `name` per row of a csv text of a run.
fn values(text: &str, name: &str) -> Vec<f64> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let c = head
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column {name} in {head:?}"));
    lines
        .map(|l| l.split(',').nth(c).unwrap().parse::<f64>().unwrap())
        .collect()
}

/// The blending of the continuous phase (MP5e) where the liquid stays the
/// continuous phase (the three-phase column, every cell below 30 %
/// dispersed): the shares are exactly 1 for the liquid and 0 for the
/// dispersed phases, so the drag, the other forces, the virtual mass and
/// the N × N solve (no drag between air and oil there) give the profiles
/// of the same case without blending to round-off, and nowhere is the
/// liquid the dispersed phase.
#[test]
fn blending_keeps_a_bubbly_column() {
    for (vm, tag) in [("", "blend0"), ("virtual_mass = 0.5\n", "blendvm")] {
        let plain = three_phase_with(&format!("transport = \"bounded\"\n{vm}"));
        let blended = three_phase_with(&format!(
            "transport = \"bounded\"\n{vm}blending = {{ liquid_diameter = 1.0e-3 }}"
        ));
        let a = run_file(&plain, &format!("{tag}a"), "line_axis.csv");
        let b = run_file(&blended, &format!("{tag}b"), "line_axis.csv");
        let mut worst: f64 = 0.0;
        for n in [
            "v",
            "alpha_gas",
            "alpha_air",
            "alpha_oil",
            "air_velocity_y",
            "oil_velocity_y",
        ] {
            let (x, y) = (values(&a, n), values(&b, n));
            let scale = x.iter().fold(0.0_f64, |m, v| m.max(v.abs())).max(1e-30);
            for (p, q) in x.iter().zip(&y) {
                worst = worst.max((p - q).abs() / scale);
            }
        }
        assert!(worst < 1e-9, "{tag}: the profiles differ by {worst:.3e}");
        let share = values(&b, "liquid_continuous_share");
        assert!(share.iter().all(|s| *s == 1.0), "{share:?}");
        let t = run_file(&blended, &format!("{tag}c"), "two_fluid.csv");
        let v = values(&t, "liquid_dispersed_volume");
        assert!(v.iter().all(|x| *x == 0.0), "{v:?}");
        println!("blending, liquid continuous ({tag}): profiles differ by {worst:.1e}");
    }
}

/// A uniform up-flow of steam as the continuous phase (90 %) that carries
/// water drops of 0.1 mm and air bubbles of 3 mm (5 % each) with the
/// blending (MP5e): in the filled column every phase's drag balances its
/// weight against the mixture's, K_km (u_m − u_k) = α_k (ρ_k − ρ_mix) |g|
/// (the pressure carries the mixture), with the drag of a drop in steam
/// (Schiller & Naumann) for the water against the steam and the drag of
/// the air against the steam as the pair of two dispersed phases that
/// the N × N solve couples; the liquid is the dispersed phase everywhere.
/// The water and the air enter with the velocities of that balance at
/// the inflow fractions (steam 4 m/s, water 3.6659, air 6.1577: the air is
/// lighter than the mixture and rises through the steam), so the column
/// is uniform once the start has died out (0.4 s, ten relaxation times
/// ρ_l d²/18μ_g of the drops); a column that enters off the balance
/// develops over some 0.15 m.
#[test]
fn blending_balances_drops_in_a_steam_column() {
    use foehncraft_flow::twofluid::TwoFluid;
    use foehncraft_kernels::twofluid::{blend_shares, drag_k_in, pair_drag};
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let from = "[two_fluid]\nsurface_tension = 0.072\nlift = \"none\"\nwall_lubrication = \"none\"\n[two_fluid.gas]\nname = \"air\"\ndensity = 1.2\nviscosity = 1.8e-5\ndiameter = 4.0e-3\n[two_fluid.inflow.ymin]\nalpha = 0.05\n";
    assert!(base.contains(from), "the column case file changed");
    let to = "[two_fluid]\nsurface_tension = 0.0589\nlift = \"none\"\nwall_lubrication = \"none\"\ntransport = \"bounded\"\nblending = { liquid_diameter = 0.1e-3 }\n\
[[two_fluid.phase]]\nname = \"steam\"\ndensity = 0.5977\nviscosity = 1.227e-5\ndiameter = 7.0e-3\ninitial = 0.9\n[two_fluid.phase.inflow.ymin]\nalpha = 0.9\nvelocity = [0.0, 4.0, 0.0]\n\
[[two_fluid.phase]]\nname = \"air\"\ndensity = 0.946\nviscosity = 2.19e-5\ndiameter = 3.0e-3\ninitial = 0.05\n[two_fluid.phase.inflow.ymin]\nalpha = 0.05\nvelocity = [0.0, 6.1577, 0.0]\n";
    let text = base
        .replace(from, to)
        .replace(
            "density = 998.2\nviscosity = 1.0e-3",
            "density = 958.4\nviscosity = 2.82e-4",
        )
        .replace(
            "velocity = [0.0, 0.5, 0.0]",
            "velocity = [0.0, 3.6659, 0.0]",
        )
        .replace("time_step = 2.0e-3", "time_step = 5.0e-4")
        .replace("steps = 200", "steps = 800");
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("steamcol");
    run(&case, "steamcol", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("line_axis.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let kcs = TwoFluid::constants_all(&case).unwrap();
    let (ks, ka) = (&kcs[0], &kcs[1]);
    let (rho_l, g) = (ks.rho_l, 9.81);
    let mut n = 0;
    let mut worst: f64 = 0.0;
    for r in rows
        .iter()
        .filter(|r| r[col("y")] > 0.08 && r[col("y")] < 0.17)
    {
        let (a_s, a_a) = (r[col("alpha_steam")], r[col("alpha_air")]);
        let a_l = 1.0 - a_s - a_a;
        assert_eq!(
            r[col("liquid_continuous_share")],
            0.0,
            "the liquid must be dispersed"
        );
        let s = blend_shares(2, &[a_s, a_a, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 0.3, 0.7);
        assert_eq!((s[0], s[1], s[2]), (1.0, 0.0, 0.0));
        let rho_mix = a_l * rho_l + a_s * ks.rho_g + a_a * ka.rho_g;
        let (ul, us, ua) = (
            r[col("v")],
            r[col("steam_velocity_y")],
            r[col("air_velocity_y")],
        );
        // the water drops in the steam
        let k_l = drag_k_in(
            a_l,
            rho_l,
            0.1e-3,
            a_s,
            ks.rho_g,
            ks.mu_g,
            ks.sigma,
            g,
            (us - ul).abs(),
            1e-6,
        );
        let want_l = a_l * (rho_l - rho_mix) * g;
        // the air against the steam: the pair of two dispersed phases
        let k_a = pair_drag(ka, a_a, s[1], ks, a_s, s[0], (us - ua).abs());
        let want_a = a_a * (ka.rho_g - rho_mix) * g;
        let (got_l, got_a) = (k_l * (us - ul), k_a * (us - ua));
        let e = ((got_l - want_l) / want_l)
            .abs()
            .max(((got_a - want_a) / want_a).abs());
        worst = worst.max(e);
        assert!(
            e < 3e-3,
            "y {:.3}: drops K u {got_l:.4} against {want_l:.4}, air {got_a:.4} against {want_a:.4}",
            r[col("y")]
        );
        n += 1;
    }
    assert!(n > 8, "too few points in the filled column ({n})");
    println!("steam column: drag balance of drops and air within {worst:.1e} (relative)");
}

/// Oil and water in a closed box separate into two layers with the
/// blending (MP5e, `two_fluid_oil_water_settling.toml`): the oil keeps its
/// volume, the interface ends at half the height within one cell, the
/// upper layer is oil with the water dispersed in it, the lower water;
/// the volume where the water is the dispersed phase is half the box.
#[test]
fn blending_separates_oil_and_water() {
    let text = std::fs::read_to_string(cases().join("two_fluid_oil_water_settling.toml")).unwrap();
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("settling");
    run(&case, "settling", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("two_fluid.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (v0, v1) = (rows[0][col("volume")], rows.last().unwrap()[col("volume")]);
    let box_volume = 0.04 * 0.1 * 0.001;
    assert!(
        (v1 / (0.5 * box_volume) - 1.0).abs() < 1e-6,
        "oil volume {v0} -> {v1}"
    );
    let inverted = rows.last().unwrap()[col("liquid_dispersed_volume")];
    assert!(
        (inverted / (0.5 * box_volume) - 1.0).abs() < 0.1,
        "the water is dispersed in {inverted:e} m3 of {box_volume:e}"
    );
    let (head, rows) = table(&dir.join("line_centre.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (cy, ca) = (col("y"), col("alpha_gas"));
    // the interface: α_oil = 0.5, interpolated between the line points
    let mut level = f64::NAN;
    for w in rows.windows(2) {
        let (a, b) = (w[0][ca] - 0.5, w[1][ca] - 0.5);
        if a < 0.0 && b >= 0.0 {
            level = w[0][cy] + (w[1][cy] - w[0][cy]) * a / (a - b);
        }
    }
    assert!((level - 0.05).abs() < 2.5e-3, "interface at {level} m");
    let mean = |lo: f64, hi: f64| -> f64 {
        let v: Vec<f64> = rows
            .iter()
            .filter(|r| r[cy] > lo && r[cy] < hi)
            .map(|r| r[ca])
            .collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let (top, bottom) = (mean(0.07, 0.1), mean(0.0, 0.03));
    assert!(
        top > 0.95 && bottom < 0.05,
        "oil above {top:.4}, below {bottom:.4}"
    );
    // the oil under the lid is at rest: the pressure gradient of the cells
    // at the lid carries the weight of the oil (it was pushed into the lid
    // at 0.24 m/s before)
    let lid = rows
        .iter()
        .filter(|r| r[cy] > 0.095)
        .map(|r| r[col("v_gas")].abs())
        .fold(0.0, f64::max);
    assert!(lid < 1e-3, "the oil under the lid moves at {lid:e} m/s");
    println!(
        "settling: interface at {:.2} mm, oil {top:.4} above and {bottom:.4} below, water dispersed in {:.3} of the box, oil under the lid at {lid:.1e} m/s",
        1e3 * level,
        inverted / box_volume
    );
}

/// `name` of the example cases with the edits `(from, to)`, every one of
/// which must find its text.
fn edited(name: &str, edits: &[(&str, &str)]) -> FlowCase {
    let mut text = std::fs::read_to_string(cases().join(name))
        .unwrap()
        .replace("\r\n", "\n");
    for (from, to) in edits {
        assert!(text.contains(from), "{name} has no `{from}`");
        text = text.replace(from, to);
    }
    FlowCase::from_toml(&text, &cases()).unwrap()
}

/// A light layer over water at rest stays at rest with the face-based
/// pressure force (D555): air (density ratio 832) and oil (1.17), a sharp
/// interface from `initial`. With the force of the cells the air stirs
/// the box at metres per second within the same time.
#[test]
fn layers_at_rest_stay_at_rest() {
    for (rho, bound) in [("1.2", 1e-6), ("850.0", 1e-8)] {
        let case = edited(
            "two_fluid_sloshing_layers.toml",
            &[
                ("cells = [80, 40, 1]", "cells = [16, 20, 1]"),
                ("density = 1.2\n", &format!("density = {rho}\n")),
                (
                    "clamp((y - 0.05 - 0.004*cos(pi*x/0.2))/0.0025 + 0.5, 0, 1)",
                    "if(y > 0.05, 1, 0)",
                ),
                ("steps = 700", "steps = 60"),
                ("fields_every = 10", "fields_every = 60"),
                // the centres of a column of cells: between two of them the line
                // interpolates α and the velocities one by one, and their
                // product at the interface is not the velocity of the mixture
                (
                    "from = [0.00125, 0.0, 0.0005]\nto = [0.00125, 0.1, 0.0005]\npoints = 81",
                    "from = [0.00625, 0.0025, 0.0005]\nto = [0.00625, 0.0975, 0.0005]\npoints = 20",
                ),
            ],
        );
        let dir = out(&format!("layers_{rho}"));
        let rep = run(&case, "layers", &dir, |_| {}).unwrap();
        // nothing flows, which is no imbalance of the volume
        assert!(rep.failures.is_empty(), "{:?}", rep.failures);
        let (head, rows) = table(&dir.join("line_left.csv"));
        let col = |n: &str| head.iter().position(|h| h == n).unwrap();
        // the velocity of the mixture: an absent phase carries the slip of
        // its last drop
        let mut worst: f64 = 0.0;
        for r in &rows {
            let (a, sharp) = (r[col("alpha_gas")], (r[col("y")] - 0.05).abs() > 2.6e-3);
            for (l, g) in [("u", "u_gas"), ("v", "v_gas")] {
                worst = worst.max(((1.0 - a) * r[col(l)] + a * r[col(g)]).abs());
            }
            let layer = f64::from(r[col("y")] > 0.05);
            assert!(!sharp || (a - layer).abs() < 1e-6, "alpha {a} at {r:?}");
        }
        println!("layers at rest, {rho} kg/m3 over water: {worst:.1e} m/s after 60 ms");
        assert!(worst < bound, "{rho} kg/m3: {worst:e} m/s");
    }
}

/// Air over water in a closed box swings at the period of two layers in
/// linear theory (Lamb; `two_fluid_sloshing_layers.toml` on a coarse
/// mesh, D555): after half a period the surface is tilted the other way by
/// nearly the start height, at a quarter of it, it is level.
#[test]
fn a_two_layer_wave_swings_at_the_period_of_theory() {
    let (length, h, g) = (0.2_f64, 0.05_f64, 9.81_f64);
    let (rho_w, rho_a) = (998.2_f64, 1.2_f64);
    let k = std::f64::consts::PI / length;
    let w2 = g * k * (rho_w - rho_a) * (k * h).tanh() / (rho_w + rho_a);
    let period = 2.0 * std::f64::consts::PI / w2.sqrt();
    // the tilt (h_left − h_right)/2 of the surface after `steps` steps, in
    // parts of the start, from the water on the lines at both walls
    let tilt = |steps: usize| -> f64 {
        let case = edited(
            "two_fluid_sloshing_layers.toml",
            &[
                ("cells = [80, 40, 1]", "cells = [40, 20, 1]"),
                ("/0.0025 + 0.5", "/0.005 + 0.5"),
                ("time_step = 1.0e-3", "time_step = 2.0e-3"),
                ("steps = 700", &format!("steps = {steps}")),
                ("fields_every = 10", "fields_every = 1000"),
                ("[0.00125, 0.0, 0.0005]", "[0.0025, 0.0, 0.0005]"),
                ("[0.00125, 0.1, 0.0005]", "[0.0025, 0.1, 0.0005]"),
                ("[0.19875, 0.0, 0.0005]", "[0.1975, 0.0, 0.0005]"),
                ("[0.19875, 0.1, 0.0005]", "[0.1975, 0.1, 0.0005]"),
            ],
        );
        let dir = out(&format!("sloshing_{steps}"));
        run(&case, "sloshing", &dir, |_| {}).unwrap();
        let water = |name: &str| -> f64 {
            let (head, rows) = table(&dir.join(name));
            let col = |n: &str| head.iter().position(|h| h == n).unwrap();
            let mean: f64 = rows
                .windows(2)
                .map(|w| {
                    let (a, b) = (&w[0], &w[1]);
                    (b[col("y")] - a[col("y")])
                        * (1.0 - 0.5 * (a[col("alpha_gas")] + b[col("alpha_gas")]))
                })
                .sum();
            mean
        };
        (water("line_left.csv") - water("line_right.csv")) / (2.0 * 0.004)
    };
    let quarter = (0.25 * period / 2e-3).round() as usize;
    let (q, half) = (tilt(quarter), tilt(2 * quarter));
    println!("two layers, period {period:.4} s: tilt {q:.3} after a quarter, {half:.3} after half");
    // (level at a quarter: 0.06 is 1 % of the period)
    assert!(q.abs() < 0.1, "tilt {q} after a quarter of the period");
    assert!(
        (-1.02..-0.85).contains(&half),
        "tilt {half} after half a period"
    );
}

/// The bubble column keeps its drag balance with the face-based pressure
/// force (D555), and a restart goes on where the run stopped.
#[test]
fn the_face_force_keeps_the_column_and_the_restart() {
    let case = |steps: usize| {
        let mut c = edited(
            "two_fluid_column.toml",
            &[(
                "[two_fluid]\n",
                "[two_fluid]\ntransport = \"bounded\"\npressure_force = \"face\"\n",
            )],
        );
        c.time.as_mut().unwrap().steps = Some(steps);
        c
    };
    let whole = out("face_whole");
    run(&case(200), "face_whole", &whole, |_| {}).unwrap();
    let (head, rows) = table(&whole.join("line_axis.csv"));
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let ut = 2.0_f64.sqrt() * (9.81 * (998.2 - 1.2) * 0.072_f64).powf(0.25) / 998.2_f64.sqrt();
    let mut n = 0;
    for r in rows
        .iter()
        .filter(|r| r[col("y")] > 0.02 && r[col("y")] < 0.18)
    {
        let slip = r[col("v_gas")] - r[col("v")];
        let exact = ut * (1.0 - r[col("alpha_gas")]).sqrt();
        assert!(
            (slip - exact).abs() < 2e-3 * exact,
            "slip {slip} against {exact}"
        );
        n += 1;
    }
    assert!(n > 20, "too few points in the filled column ({n})");
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let mut first = case(20);
    first.run.restart_final = true;
    let a = out("face_a");
    run(&first, "face_a", &a, |_| {}).unwrap();
    let one = out("face_one");
    run(&case(40), "face_one", &one, |_| {}).unwrap();
    let mut second = case(40);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("face_b");
    run(&second, "face_b", &b, |_| {}).unwrap();
    let (_, r1) = table(&one.join("line_axis.csv"));
    let (_, r2) = table(&b.join("line_axis.csv"));
    let mut worst: f64 = 0.0;
    for (x, y) in r1.iter().flatten().zip(r2.iter().flatten()) {
        worst = worst.max((x - y).abs());
    }
    println!("restart with the face force: profiles differ by {worst:.1e}");
    assert!(worst < 1e-9, "the profiles differ by {worst:.3e}");
}

/// The refusals of the face-based pressure force and of a start fraction
/// given as an expression (D555).
#[test]
fn face_force_refusals() {
    let base = std::fs::read_to_string(cases().join("two_fluid_sloshing_layers.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    // the fractions of the first-order transport do not add up to one
    let upwind = base.replace("transport = \"bounded\"\n", "");
    assert_eq!(refused(&upwind), "TWF001");
    // a fraction outside 0 to 1 in some cell
    for bad in ["y/0.05", "-0.1"] {
        let i = base.find("initial = ").unwrap();
        let j = i + base[i..].find('\n').unwrap();
        let text = format!("{}initial = \"{bad}\"{}", &base[..i], &base[j..]);
        assert_eq!(refused(&text), "TWF001", "initial = {bad}");
    }
}

/// The bubble column of `two_fluid_column.toml` with the standard k-ε for
/// the liquid and `[two_fluid.turbulence]` (MP5b, `setting` its keys),
/// started and fed at the equilibrium of the bubble-induced turbulence of
/// the column (`start`: α, u_l, k, ε).
fn column_with_turbulence(setting: &str, start: [f64; 4]) -> String {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let [a, ul, k, e] = start;
    let omega = e / (0.09 * k);
    let mut text = base
        .replace(
            "[initial]\nvelocity = [0.0, 0.5, 0.0]\n",
            &format!(
                "[turbulence]\nmodel = \"k-epsilon\"\n\n[initial]\nvelocity = [0.0, {ul}, 0.0]\nk = {k}\nomega = {omega}\n"
            ),
        )
        .replace(
            "[two_fluid]\nsurface_tension = 0.072\n",
            &format!("[two_fluid]\nsurface_tension = 0.072\ninitial = {a}\n"),
        )
        .replace(
            "type = \"velocity-inlet\"\nvelocity = [0.0, 0.5, 0.0]\n",
            &format!("type = \"velocity-inlet\"\nvelocity = [0.0, 0.5, 0.0]\nk = {k}\nepsilon = {e}\n"),
        )
        .replace("steps = 200", "steps = 300");
    text.push_str(&format!("\n[two_fluid.turbulence]\n{setting}\n"));
    assert!(
        text.contains("k-epsilon") && text.contains("initial = "),
        "the column case file changed"
    );
    text
}

/// The column's state of the drag balance (Ishii & Zuber, distorted
/// regime): α, u_l, slip and K for the inflow of the case (j_L = 0.475,
/// j_G = 0.05 (0.5 + U_T)).
fn column_balance(c: &foehncraft_kernels::twofluid::Constants<f64>) -> (f64, f64, f64, f64) {
    use foehncraft_kernels::twofluid::drag_k_swarm;
    let g = 9.81;
    let ut = 2.0_f64.sqrt() * (g * (c.rho_l - c.rho_g) * c.sigma).powf(0.25) / c.rho_l.sqrt();
    let (jl, jg) = (0.5 * 0.95, 0.05 * (0.5 + ut));
    let mut a: f64 = 0.05;
    for _ in 0..200 {
        let ul = jl / (1.0 - a);
        let slip = ut * (1.0 - a).sqrt();
        a = jg / (ul + slip);
    }
    let ul = jl / (1.0 - a);
    let slip = ut * (1.0 - a).sqrt();
    (a, ul, slip, drag_k_swarm(c, a, a, slip, c.d))
}

/// The bubble-induced turbulence of Ma et al. (2017) in a uniform bubble
/// column (MP5b): no shear, so the liquid's standard k-ε holds the
/// equilibrium of the sources alone, ε = S_k/(ρ_l α_l) and
/// k = C_ε2 ε²/(S_ε/(ρ_l α_l)), with S_k = min(0.18 Re^0.23, 1) K u_r²
/// and S_ε = 0.3 C_D (u_r/d) S_k of the local fraction and slip; the
/// gas's own k holds the equilibrium of its exchange with the liquid,
/// (2/τ_r)(R k_l − k_g) = ε_g and (2/τ_r)(R ε_l − ε_g) = C_ε2 ε_g²/k_g,
/// with Tchen's ratio R of the response time τ_r = (ρ_g + C_A ρ_l)/(K/α).
/// The source written as a field is S_k per unit volume.
#[test]
fn bubble_induced_turbulence_column_equilibrium() {
    use foehncraft_flow::twofluid::TwoFluid;
    use foehncraft_flow::twofluid::phase_turbulence::{amplitude, bubble_sources, response_ratio};
    use foehncraft_kernels::twofluid::drag_k_swarm;
    let probe = column_with_turbulence("", [0.05, 0.5, 1e-3, 1e-3]);
    let c = TwoFluid::constants(&FlowCase::from_toml(&probe, &cases()).unwrap()).unwrap();
    assert_eq!(
        c.sato, 0.0,
        "Sato's viscosity is off with the sources of Ma et al."
    );
    let c2 = 1.92;
    let (rho_l, mu_l) = (c.rho_l, c.mu_l);
    // the sources per unit liquid mass at fraction a and slip s
    let sources = |a: f64, s: f64| {
        let k = drag_k_swarm(&c, a, a, s, c.d);
        let (sk, se) = bubble_sources(k, a, c.alpha_min, s, c.d, rho_l, mu_l);
        let m = rho_l * (1.0 - a);
        (sk, sk / m, se / m, k)
    };
    let (a0, ul0, s0, _) = column_balance(&c);
    let (_, e0, se0, _) = sources(a0, s0);
    let k0 = c2 * e0 * e0 / se0;
    let text = column_with_turbulence("", [a0, ul0, k0, e0]);
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("bit_column");
    run(&case, "bit_column", &dir, |_| {}).unwrap();
    let (head, rows) = table(&dir.join("line_axis.csv"));
    let col = |n: &str| {
        head.iter()
            .position(|h| h == n)
            .unwrap_or_else(|| panic!("no column {n} in {head:?}"))
    };
    let (cy, cv, ca, cg) = (col("y"), col("v"), col("alpha_gas"), col("v_gas"));
    let (ck, ce, cs) = (col("k"), col("epsilon"), col("bubble_turbulence_source"));
    let (ckg, cng) = (col("k_air"), col("nu_t_air"));
    let ca_resp = 0.5;
    let b = amplitude(c.rho_g, rho_l, ca_resp);
    let mut n = 0;
    let mut worst: [f64; 4] = [0.0; 4];
    for r in rows.iter().filter(|r| r[cy] > 0.06 && r[cy] < 0.18) {
        let (a, slip) = (r[ca], r[cg] - r[cv]);
        let (sk, e, se, kd) = sources(a, slip);
        let kl = c2 * e * e / se;
        let dev = |x: f64, y: f64| (x - y).abs() / y.abs();
        worst[0] = worst[0].max(dev(r[cs], sk));
        worst[1] = worst[1].max(dev(r[ce], e));
        worst[2] = worst[2].max(dev(r[ck], kl));
        // the gas: its exchange balance, solved for k_g by bisection
        let tau_r = (c.rho_g + ca_resp * rho_l) / (kd / a);
        let el = r[ce];
        let rr = response_ratio(1.5 * 0.09 * r[ck] / el / tau_r, b);
        let rate = 2.0 / tau_r;
        // ε_g of the k balance, then the residual of the ε balance
        let f = |kg: f64| {
            let eg = rate * (rr * r[ck] - kg);
            rate * (rr * el - eg) - c2 * eg * eg / kg
        };
        let (mut lo, mut hi) = (1e-9 * r[ck], rr * r[ck]);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(lo) * f(mid) <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let kg = 0.5 * (lo + hi);
        worst[3] = worst[3].max(dev(r[ckg], kg));
        // the gas's eddy viscosity is C_μ k_g²/ε_g
        let eg = rate * (rr * r[ck] - kg);
        assert!(
            dev(r[cng], 0.09 * kg * kg / eg) < 0.02,
            "y {:.3}: nu_t_air {} against {}",
            r[cy],
            r[cng],
            0.09 * kg * kg / eg
        );
        n += 1;
    }
    println!(
        "bubble-induced turbulence column: S_k {:.1e}, eps {:.1e}, k {:.1e}, k_air {:.1e} (largest relative deviations)",
        worst[0], worst[1], worst[2], worst[3]
    );
    assert!(n > 20, "too few points ({n})");
    assert!(worst[0] < 2e-3, "S_k off by {:.3e}", worst[0]);
    assert!(worst[1] < 5e-3, "epsilon off by {:.3e}", worst[1]);
    assert!(worst[2] < 5e-3, "k off by {:.3e}", worst[2]);
    assert!(worst[3] < 1e-2, "k_air off by {:.3e}", worst[3]);
    // the run table of the steps: few outer iterations
    let (head, rows) = table(&dir.join("history.csv"));
    let outer = head.iter().position(|h| h == "outer").unwrap();
    assert!(rows.last().unwrap()[outer] <= 4.0);
    // with the liquid's eddy viscosity for the gas (dispersed = "liquid")
    // the liquid's k and ε are the same but for the gas's viscous stress,
    // which differs by its eddy viscosity (found 1e-6), and no gas fields
    // are written
    let liquid = column_with_turbulence("dispersed = \"liquid\"", [a0, ul0, k0, e0]);
    let l = run_file(&liquid, "bit_column_liquid", "line_axis.csv");
    let own = std::fs::read_to_string(dir.join("line_axis.csv")).unwrap();
    let own: String = own
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    for name in ["k", "epsilon", "alpha_gas"] {
        let (x, y) = (values(&own, name), values(&l, name));
        for (p, q) in x.iter().zip(&y) {
            assert!(
                (p - q).abs() <= 1e-4 * p.abs().max(1e-12),
                "{name}: {p} against {q}"
            );
        }
    }
    assert!(!l.lines().next().unwrap().contains("k_air"));
}

/// The settings `[two_fluid.turbulence]` does not work with (MP5b).
#[test]
fn phase_turbulence_refusals() {
    let base = std::fs::read_to_string(cases().join("two_fluid_column.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    // without a turbulence model
    assert_eq!(
        refused(&format!("{base}\n[two_fluid.turbulence]\n")),
        "TWF001"
    );
    let keps = column_with_turbulence("", [0.05, 0.5, 1e-3, 1e-3]);
    // a negative added mass
    assert_eq!(refused(&format!("{keps}added_mass = -0.5\n")), "TWF001");
    // an own model per phase with k-ε-ζ-f (the liquid's works)
    let zf = keps.replace("model = \"k-epsilon\"", "model = \"k-epsilon-zeta-f\"");
    assert_eq!(refused(&zf), "TWF002");
}

/// A run with the turbulence of the phases (MP5b) continues from its
/// restart file as if it had not stopped: the own k and ε of the gas are
/// in the file.
#[test]
fn restart_continues_with_phase_turbulence() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let text = column_with_turbulence("", [0.05, 0.5, 1e-2, 1e-1]);
    let steps = |n: usize| -> FlowCase {
        let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
        c.time.as_mut().unwrap().steps = Some(n);
        c
    };
    let whole = out("pt_whole");
    run(&steps(40), "pt_whole", &whole, |_| {}).unwrap();
    let mut first = steps(20);
    first.run.restart_final = true;
    let a = out("pt_a");
    run(&first, "pt_a", &a, |_| {}).unwrap();
    let mut second = steps(40);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("pt_b");
    run(&second, "pt_b", &b, |_| {}).unwrap();
    let (h1, r1) = table(&whole.join("line_axis.csv"));
    let (h2, r2) = table(&b.join("line_axis.csv"));
    assert_eq!(h1, h2);
    assert!(h1.iter().any(|h| h == "k_air"));
    let mut worst: f64 = 0.0;
    for (x, y) in r1.iter().zip(&r2) {
        for (p, q) in x.iter().zip(y) {
            worst = worst.max((p - q).abs() / p.abs().max(1e-12));
        }
    }
    println!("restart with the phases' turbulence: profiles differ by {worst:.1e}");
    assert!(worst < 1e-9, "the profiles differ by {worst:.3e}");
}

/// The value of column `name` in the last row of `two_fluid.csv` of the
/// run in `dir`.
fn last_of(dir: &Path, name: &str) -> f64 {
    let (head, rows) = table(&dir.join("two_fluid.csv"));
    let c = head
        .iter()
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name} in {head:?}"));
    rows.last().unwrap()[c]
}

/// The case file `name` with `steps` time steps and the text `extra`
/// appended to its `[two_fluid.energy]` table.
fn energy_case(name: &str, steps: usize, extra: &str) -> FlowCase {
    let text = std::fs::read_to_string(cases().join(name))
        .unwrap()
        .replace("\r\n", "\n")
        .replace(
            "[two_fluid.energy]\n",
            &format!("[two_fluid.energy]\n{extra}"),
        );
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    c.time.as_mut().unwrap().steps = Some(steps);
    c
}

/// Bubbles in a pipe on a wedge get no velocity around the axis: the side
/// planes have the fractions of their cell whatever the sign of the
/// round-off flux through them (it was 6e-5 m/s after five steps).
#[cfg(feature = "hdf5")]
#[test]
fn bubbles_in_a_wedge_get_no_swirl() {
    let case = energy_case("bubbly_pipe_air_steam.toml", 5, "");
    let dir = out("wedge_bubbles");
    run(&case, "wedge_bubbles", &dir, |_| {}).unwrap();
    let r = foehncraft_flow::restart::read(&dir.join("restart.h5")).unwrap();
    let fastest = |u: &[f64]| u.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    assert!(fastest(&r.state.u.x) > 1.0, "the pipe flows");
    let swirl = fastest(&r.state.u.z);
    assert!(swirl < 1e-12, "swirl of {swirl} m/s");
}

/// The heat exchange of the phases (MP5c): air at 350 K in water at 300 K
/// at rest. The implicit exchange of a cell gives the difference
/// 50 K/(1 + λ Δt)ⁿ, λ = H (1/C_l + 1/C_g), exactly, and keeps C_l T_l +
/// C_g T_g; with a heated wall the heat content grows by the wall heat.
#[test]
fn phase_temperatures_relax_exactly() {
    let dir = out("relax");
    run(
        &energy_case("two_fluid_heat_relaxation.toml", 30, ""),
        "relax",
        &dir,
        |_| {},
    )
    .unwrap();
    let ai = 6.0 * 0.1 / 2e-3;
    let (hl, hg) = (2.0 * 0.6 / 2e-3 * ai, 2.0 * 0.026 / 2e-3 * ai);
    let h = hl * hg / (hl + hg);
    let (cl, cg) = (0.9 * 998.2 * 4180.0, 0.1 * 1.2 * 1005.0);
    let lam = h * (1.0 / cl + 1.0 / cg);
    let tl = last_of(&dir, "liquid_temperature_max");
    let tg = last_of(&dir, "temperature_air_max");
    let exact = 50.0 / (1.0 + lam * 1e-3_f64).powi(30);
    assert!(
        ((tg - tl) - exact).abs() < 1e-9 * exact,
        "difference {} against {exact}",
        tg - tl
    );
    let sum = cl * tl + cg * tg - (cl * 300.0 + cg * 350.0);
    assert!(sum.abs() < 1e-12 * cl * 300.0, "the heat changed by {sum}");
    assert!(last_of(&dir, "heat_imbalance_relative").abs() < 1e-9);
    // 1 kW/m² into the liquid through one wall: the heat grows by Q t
    let dir = out("relax_heated");
    run(
        &energy_case(
            "two_fluid_heat_relaxation.toml",
            30,
            "heat_flux = { xmin = 1000.0 }\n",
        ),
        "relax_heated",
        &dir,
        |_| {},
    )
    .unwrap();
    let q = last_of(&dir, "wall_heat");
    assert!((q - 1000.0 * 0.01 * 0.001).abs() < 1e-12, "wall heat {q}");
    let e = last_of(&dir, "heat_imbalance_relative");
    assert!(e.abs() < 1e-8, "heat balance {e}");
}

/// Flashing at the local saturation temperature (MP5c): water at 10 bar,
/// 0.5 K superheated, makes steam until it reaches T_sat = 453.0356 K of
/// IAPWS-IF97; the heat with the latent part of the steam and the
/// enthalpy that left balance to the lag of the rate (first order).
#[test]
fn superheated_water_flashes_to_saturation() {
    let dir = out("flash");
    run(
        &energy_case("two_fluid_flashing_box.toml", 600, ""),
        "flash",
        &dir,
        |_| {},
    )
    .unwrap();
    let ts = foehncraft_kernels::steam::t_sat(1e6);
    for name in [
        "liquid_temperature_min",
        "liquid_temperature_max",
        "temperature_steam_max",
    ] {
        let t = last_of(&dir, name);
        assert!((t - ts).abs() < 1e-6, "{name} {t} against T_sat {ts}");
    }
    let e = last_of(&dir, "heat_imbalance_relative");
    assert!(e.abs() < 3e-4, "heat balance {e}");
    // the steam made: about c_p,l ΔT/h_fg of the liquid (0.95 kg/m³)
    let v = last_of(&dir, "volume") + last_of(&dir, "volume_out");
    let made = (v - 0.01 * 1e-7) * 5.145 / 1e-7;
    assert!((0.85..1.0).contains(&made), "steam made {made} kg/m³");
}

/// A restart of a run with the energy and the phase change continues it.
#[test]
fn restart_continues_the_phase_energy() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let whole = out("en_whole");
    run(
        &energy_case("two_fluid_flashing_box.toml", 60, ""),
        "en_whole",
        &whole,
        |_| {},
    )
    .unwrap();
    let mut first = energy_case("two_fluid_flashing_box.toml", 30, "");
    first.run.restart_final = true;
    let a = out("en_a");
    run(&first, "en_a", &a, |_| {}).unwrap();
    let mut second = energy_case("two_fluid_flashing_box.toml", 60, "");
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("en_b");
    run(&second, "en_b", &b, |_| {}).unwrap();
    for name in [
        "volume",
        "liquid_temperature_max",
        "temperature_steam_max",
        "heat",
        "heat_imbalance_relative",
    ] {
        let (x, y) = (last_of(&whole, name), last_of(&b, name));
        assert!(
            (x - y).abs() <= 1e-12 * x.abs().max(1e-300),
            "{name}: {x} against {y}"
        );
    }
}

/// The settings `[two_fluid.energy]` refuses.
#[test]
fn energy_refusals() {
    let base = std::fs::read_to_string(cases().join("two_fluid_heat_relaxation.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    // a phase without its heat
    let no_phase = base.replace(
        "[two_fluid.energy.phase.air]\n",
        "[two_fluid.energy.phase.oil]\n",
    );
    assert_eq!(refused(&no_phase), "TWF001");
    // an ideal gas without its molar mass
    let ideal = base.replace(
        "conductivity = 0.026\n",
        "conductivity = 0.026\ndensity = \"ideal-gas\"\n",
    );
    assert_eq!(refused(&ideal), "TWF001");
    // phase change of a phase that is not steam of IF97
    let pc = base.replace(
        "initial_temperature = 300.0\n",
        "initial_temperature = 300.0\nphase_change = \"air\"\n",
    );
    assert_eq!(refused(&pc), "TWF001");
    // with [energy]
    let energy = format!("{base}\n[energy]\n");
    assert_ne!(refused(&energy), "");
}

/// The cavitation box (CV1) with `steps` time steps, each `(from, to)` of
/// `edits` replaced in the case file.
fn cavitation_case(steps: usize, edits: &[(&str, &str)]) -> FlowCase {
    let mut text = std::fs::read_to_string(cases().join("two_fluid_cavitation_box.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    for (from, to) in edits {
        assert!(text.contains(from), "no `{from}` in the case");
        text = text.replace(from, to);
    }
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    c.time.as_mut().unwrap().steps = Some(steps);
    c
}

/// A column of `cavitation.csv` of the run in `dir`.
fn cavitation_column(dir: &Path, name: &str) -> Vec<f64> {
    let (head, rows) = table(&dir.join("cavitation.csv"));
    let c = head
        .iter()
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name} in {head:?}"));
    rows.iter().map(|r| r[c]).collect()
}

/// Cavitation after a pressure step (CV1, check V1): the bubbles of a box
/// opened at 1000 Pa, below the vapour pressure 2339 Pa, grow at the
/// speed of Rayleigh and Plesset Ṙ = √(2/3 (p_v − p)/ρ_l). The nuclei
/// fill first (a time d₀/(6Ṙ)), then the diameter at the start of step n
/// is d₀ + 2Ṙ (t_{n−1} − d₀/(6Ṙ)); the heat ledger stays closed.
#[test]
fn bubbles_grow_at_the_rayleigh_plesset_speed() {
    let dir = out("cav_grow");
    run(&cavitation_case(100, &[]), "cav_grow", &dir, |_| {}).unwrap();
    let d = cavitation_column(&dir, "bubble_diameter_max");
    let t = cavitation_column(&dir, "time");
    let margin = cavitation_column(&dir, "pressure_above_vapour_min");
    let (d0, dt, rho): (f64, f64, f64) = (1e-5, 1e-5, 998.2);
    // with the pressure of the outlet
    let u = (2.0 * (2339.0 - 1000.0) / (3.0 * rho)).sqrt();
    // with the pressure of the run, step by step
    let mut grown = 2.0 / 3.0 * d0;
    for n in 0..d.len() {
        let line = 2.0 / 3.0 * d0 + 2.0 * u * (t[n] - dt);
        if n > 0 {
            assert!(
                (d[n] / line - 1.0).abs() < 2e-3,
                "step {}: diameter {} against {line}",
                n + 1,
                d[n]
            );
            assert!(
                (d[n] / grown - 1.0).abs() < 1e-3,
                "step {}: diameter {} against {grown}",
                n + 1,
                d[n]
            );
        }
        grown += 2.0 * (2.0 * (-margin[n]) / (3.0 * rho)).sqrt() * dt;
    }
    assert!(margin.iter().all(|&m| m < -1300.0 && m > -1340.0));
    let a = last_of(&dir, "volume");
    assert!(a > 0.0, "no vapour");
    let e = last_of(&dir, "heat_imbalance_relative");
    // (first order: the heat of the water that leaves lags its fraction)
    assert!(e.abs() < 3e-3, "heat balance {e}");
}

/// Collapse (CV1): vapour bubbles of 1.24 mm in water whose box is open at
/// 5000 Pa, above the vapour pressure, shrink at the speed of Rayleigh and
/// Plesset and are gone within d/(2Ṙ) = 0.47 ms; the vapour condensed and
/// the vapour that left the box are the vapour that was there. (The water
/// that the collapse draws in through the open top mixes into the mean
/// bubble size, so only the first step is compared with one bubble.)
#[test]
fn bubbles_collapse_above_the_vapour_pressure() {
    let dir = out("cav_collapse");
    let case = cavitation_case(
        80,
        &[
            ("pressure = 1000.0", "pressure = 5000.0"),
            ("initial = 0.0\n", "initial = 0.01\n"),
        ],
    );
    run(&case, "cav_collapse", &dir, |_| {}).unwrap();
    let v = cavitation_column(&dir, "vapour_volume");
    let d = cavitation_column(&dir, "bubble_diameter_max");
    let margin = cavitation_column(&dir, "pressure_above_vapour_min");
    let cond = cavitation_column(&dir, "condensed_sum");
    let made = cavitation_column(&dir, "vaporised_sum");
    let v0 = 0.01 * 5e-4 * 5e-4 * 5e-5;
    let d_start = (6.0 * 0.01 / (std::f64::consts::PI * 1e7)).cbrt();
    assert!((d[0] / d_start - 1.0).abs() < 1e-9, "start size {}", d[0]);
    let u: f64 = (2.0 * margin[0] / (3.0 * 998.2)).sqrt();
    let line = d_start - 2.0 * u * 1e-5;
    assert!(
        (d[1] / line - 1.0).abs() < 2e-3,
        "diameter {} against {line}",
        d[1]
    );
    assert!(v[30] > 0.0, "the vapour went too early");
    assert!(
        *v.last().unwrap() < 1e-6 * v0,
        "vapour left {}",
        v.last().unwrap()
    );
    assert_eq!(*made.last().unwrap(), 0.0);
    // the vapour mass at the start (saturated vapour at the temperature of
    // the bubbles, CV2) is what condensed and what left through the top
    let rho_v = last_of(&dir, "density_vapour_max");
    let gone = last_of(&dir, "volume_out") * rho_v;
    let m0 = v0 * rho_v;
    let e = (cond.last().unwrap() + gone) / m0 - 1.0;
    assert!(e.abs() < 1e-2, "vapour mass off by {e}");
}

/// The collapse box with the erosion indicators of `extra`.
fn erosion_case(steps: usize, extra: &str) -> FlowCase {
    let table = format!(
        "[two_fluid.cavitation.erosion]\ndriving_pressure = 5000.0\n{extra}\n[boundary.xmin]"
    );
    cavitation_case(
        steps,
        &[
            ("pressure = 1000.0", "pressure = 5000.0"),
            ("initial = 0.0\n", "initial = 0.01\n"),
            ("[boundary.xmin]", &table),
        ],
    )
}

fn erosion_last(dir: &Path, name: &str) -> f64 {
    let (head, rows) = table(&dir.join("erosion.csv"));
    let c = head.iter().position(|h| h == name).unwrap();
    rows.last().unwrap()[c]
}

/// Erosion indicators (CV6): vapour that collapses at 5000 Pa gives the
/// energy (p_d − p_v) V of the vapour condensed, whichever way it is
/// released; the books close, the three walls of the open box take their
/// solid angle of it, the wall files sum to the same energy, and the flow
/// is the flow without the indicators, bit for bit.
#[test]
fn collapse_energy_reaches_the_walls() {
    let plain = out("ero_plain");
    let base = cavitation_case(
        80,
        &[
            ("pressure = 1000.0", "pressure = 5000.0"),
            ("initial = 0.0\n", "initial = 0.01\n"),
        ],
    );
    run(&base, "ero_plain", &plain, |_| {}).unwrap();
    let vapour = cavitation_column(&plain, "vapour_volume");
    let rho_v = last_of(&plain, "density_vapour_max");
    let condensed = *cavitation_column(&plain, "condensed_sum").last().unwrap() / rho_v;
    let mut wall = Vec::new();
    for (name, release) in [("rate", "rate"), ("end", "collapse-end")] {
        let dir = out(&format!("ero_{name}"));
        let case = erosion_case(80, &format!("release = \"{release}\""));
        run(&case, "ero", &dir, |_| {}).unwrap();
        assert_eq!(cavitation_column(&dir, "vapour_volume"), vapour, "{name}");
        let get = |k: &str| erosion_last(&dir, k);
        let exact = (5000.0 - 2339.0) * condensed;
        let made = get("collapse_energy");
        assert!(
            (made / exact - 1.0).abs() < 1e-3,
            "{name}: {made} against {exact}"
        );
        let books = get("released_energy")
            + get("returned_energy")
            + get("outflow_energy")
            + get("held_energy");
        assert!(
            (books / made - 1.0).abs() < 1e-10,
            "{name}: books {books}, {made}"
        );
        // four cells about the centre, three of the four sides are walls
        let share = get("wall_energy") / get("released_energy");
        assert!(share > 0.5 && share < 0.95, "{name}: share {share}");
        let mut sum = 0.0;
        for w in ["xmin", "xmax", "ymin"] {
            let (h, rows) = table(&dir.join(format!("erosion_{w}.csv")));
            let at = |n: &str| h.iter().position(|x| x == n).unwrap();
            for r in &rows {
                sum += r[at("area")] * r[at("energy")];
                assert!(r[at("aggressiveness")] <= r[at("power_max")] * (1.0 + 1e-12));
                assert!(r[at("aggressiveness")] >= r[at("power_mean")]);
                assert!((r[at("wall_pressure_max")] - 5000.0).abs() < 100.0);
            }
        }
        assert!((sum / get("wall_energy") - 1.0).abs() < 1e-10);
        wall.push(get("wall_power_max"));
        if name == "end" {
            // nothing leaves before the bubbles are nuclei (0.47 ms)
            let (h, rows) = table(&dir.join("erosion.csv"));
            let c = h.iter().position(|x| x == "released_energy").unwrap();
            assert_eq!(rows[30][c], 0.0);
            assert!(get("released_energy") > 0.5 * made);
        }
    }
}

/// A restart continues the erosion indicators: 20 + 60 steps against 80,
/// and starts them when the first run had none.
#[test]
fn restart_continues_the_erosion_indicators() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let release = "release = \"collapse-end\"";
    let whole = out("ero_whole");
    run(&erosion_case(80, release), "ero_whole", &whole, |_| {}).unwrap();
    let a = out("ero_a");
    let mut first = erosion_case(20, release);
    first.run.restart_final = true;
    run(&first, "ero_a", &a, |_| {}).unwrap();
    let mut second = erosion_case(80, release);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("ero_b");
    run(&second, "ero_b", &b, |_| {}).unwrap();
    for name in [
        "collapse_energy",
        "released_energy",
        "outflow_energy",
        "wall_energy",
    ] {
        let (x, y) = (erosion_last(&whole, name), erosion_last(&b, name));
        assert!((x - y).abs() <= 1e-9 * x.abs(), "{name}: {x} against {y}");
    }
    let mut none = first.clone();
    none.two_fluid.cavitation.as_mut().unwrap().erosion = None;
    let c = out("ero_c");
    run(&none, "ero_c", &c, |_| {}).unwrap();
    second.run.restart = Some(c.join("restart.h5"));
    let d = out("ero_d");
    run(&second, "ero_d", &d, |_| {}).unwrap();
    let (x, y) = (
        erosion_last(&whole, "collapse_energy"),
        erosion_last(&d, "collapse_energy"),
    );
    assert!(y > 0.0 && y < x, "{y} against {x}");
}

/// The settings `[two_fluid.cavitation.erosion]` refuses.
#[test]
fn erosion_refusals() {
    let base = std::fs::read_to_string(cases().join("two_fluid_cavitation_box.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    for table in [
        "driving_pressure = -1.0",
        "driving_pressure = 1e5\nfrom = -1.0",
        "driving_pressure = \"mean\"\nwalls = [\"ymax\"]",
    ] {
        let text = base.replace(
            "[boundary.xmin]",
            &format!("[two_fluid.cavitation.erosion]\n{table}\n[boundary.xmin]"),
        );
        assert_eq!(refused(&text), "CAV001", "{table}");
    }
}

/// A restart continues cavitation: 50 + 50 steps give the vapour, the
/// bubbles and their size of 100.
#[test]
fn restart_continues_cavitation() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let whole = out("cav_whole");
    run(&cavitation_case(100, &[]), "cav_whole", &whole, |_| {}).unwrap();
    let mut first = cavitation_case(50, &[]);
    first.run.restart_final = true;
    let a = out("cav_a");
    run(&first, "cav_a", &a, |_| {}).unwrap();
    let mut second = cavitation_case(100, &[]);
    second.run.restart = Some(a.join("restart.h5"));
    let b = out("cav_b");
    run(&second, "cav_b", &b, |_| {}).unwrap();
    for name in ["vapour_volume", "bubbles", "bubble_diameter_max"] {
        let x = *cavitation_column(&whole, name).last().unwrap();
        let y = *cavitation_column(&b, name).last().unwrap();
        assert!(
            (x - y).abs() <= 1e-12 * x.abs().max(1e-300),
            "{name}: {x} against {y}"
        );
    }
}

/// The settings `[two_fluid.cavitation]` refuses.
#[test]
fn cavitation_refusals() {
    let base = std::fs::read_to_string(cases().join("two_fluid_cavitation_box.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let edit = |from: &str, to: &str| {
        assert!(base.contains(from), "no `{from}`");
        base.replace(from, to)
    };
    // without [two_fluid.energy]
    let start = base.find("[two_fluid.energy]").unwrap();
    let end = base.find("[two_fluid.cavitation]").unwrap();
    let no_energy = format!("{}{}", &base[..start], &base[end..]);
    assert_eq!(refused(&no_energy), "CAV002");
    // with the thermal phase change
    let pc = edit(
        "initial_temperature = 293.15\n",
        "initial_temperature = 293.15\nphase_change = \"vapour\"\n",
    );
    assert_eq!(refused(&pc), "CAV002");
    // a vapour that is not IF97 steam
    let ideal = edit("density = \"if97\"", "density = \"constant\"");
    assert_eq!(refused(&ideal), "CAV001");
    // a phase that is not in the case
    let phase = edit("phase = \"vapour\"", "phase = \"air\"");
    assert_eq!(refused(&phase), "CAV001");
    // a liquid of the library whose vapour is not its saturated vapour
    let liquid = edit(
        "vapour_pressure = 2339.0",
        "vapour_pressure = { liquid = \"nitrogen\" }",
    );
    assert_eq!(refused(&liquid), "CAV001");
    // a liquid that is not in the library (CV2b)
    let unknown = edit(
        "vapour_pressure = 2339.0",
        "vapour_pressure = { liquid = \"mercury\" }",
    );
    assert_eq!(refused(&unknown), "CAV001");
    // nitrogen with its saturated vapour at 293 K: above its critical point
    let warm = liquid.replace("density = \"if97\"", "density = \"saturated\"");
    assert_eq!(refused(&warm), "CAV003");
    // the saturated vapour is the vapour of cavitation only
    let liquid_sat = edit(
        "liquid_conductivity = 0.6\n",
        "liquid_conductivity = 0.6\nliquid_density = \"saturated\"\n",
    );
    assert_eq!(refused(&liquid_sat), "TWF001");
    // a largest size below the nuclei
    let size = edit("maximum_diameter = 5.0e-3", "maximum_diameter = 1.0e-6");
    assert_eq!(refused(&size), "CAV001");
    // above the critical pressure
    let crit = edit("vapour_pressure = 2339.0", "vapour_pressure = 3.0e7");
    assert_eq!(refused(&crit), "CAV003");
    // a largest vapour fraction outside (0, 1) (CV2)
    for m in ["1.0", "0.0"] {
        let cap = edit(
            "maximum_diameter = 5.0e-3",
            &format!("maximum_diameter = 5.0e-3\nvapour_max = {m}"),
        );
        assert_eq!(refused(&cap), "CAV001");
    }
}

/// In the turning box the water stays in solid-body rotation, and the
/// bubbles drift towards the axis with the terminal speed of the
/// centripetal acceleration Ω²r; with the virtual mass the Coriolis
/// acceleration 2 Ω × w of the drift turns them aside by 2 C_VM w²/(Ω r).
#[test]
fn bubbles_drift_inward_in_a_rotating_zone() {
    for (tag, extra, vm) in [
        ("plain", "initial = 0.005", 0.0),
        (
            "mass",
            "initial = 0.005\ntransport = \"bounded\"\nvirtual_mass = 0.5",
            0.5,
        ),
    ] {
        let case = edited("two_fluid_turning_box.toml", &[("initial = 0.005", extra)]);
        let dir = out(&format!("turning_{tag}"));
        run(&case, "turning", &dir, |_| {}).unwrap();
        let (head, rows) = table(&dir.join("line_ray.csv"));
        let col = |n: &str| head.iter().position(|h| h == n).unwrap();
        let (cx, cy) = (col("x"), col("y"));
        let (cu, cv, gu, gv) = (col("u"), col("v"), col("u_gas"), col("v_gas"));
        let c = foehncraft_flow::twofluid::TwoFluid::constants(&case).unwrap();
        let mut n = 0;
        for r in rows.iter().filter(|r| r[cx] > 0.012 && r[cx] < 0.03) {
            let (x, y) = (r[cx], r[cy]);
            let rad = x.hypot(y);
            let (ex, ey) = (x / rad, y / rad);
            let turn = -r[cu] * ey + r[cv] * ex;
            let (sx, sy) = (r[gu] - r[cu], r[gv] - r[cv]);
            let (inward, aside) = (-(sx * ex + sy * ey), -sx * ey + sy * ex);
            let w = foehncraft_flow::twofluid::terminal_speed(
                &foehncraft_kernels::twofluid::Constants {
                    g: [0.0, -400.0 * rad, 0.0],
                    ..c
                },
            );
            // (one minus the gas fraction and the shear of the closed box
            // are the differences left)
            let side = vm * 2.0 * w * w / (20.0 * rad);
            assert!(
                (turn - 20.0 * rad).abs() < 2e-3 * 20.0 * rad,
                "{tag} r {rad:.4}: water {turn:.6}"
            );
            assert!(
                (inward - w).abs() < 0.015 * w,
                "{tag} r {rad:.4}: inward {inward:.6} against {w:.6}"
            );
            assert!(
                (aside - side).abs() < 1.5e-4,
                "{tag} r {rad:.4}: aside {aside:.3e} against {side:.3e}"
            );
            n += 1;
        }
        assert!(n >= 3, "{n} points");
    }
}

/// A run in a rotating zone continued from a restart file gives the
/// velocities of the run in one go (the file holds the absolute fluxes).
#[test]
fn restart_continues_a_rotating_zone() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let steps = |n: usize| {
        let mut c = edited(
            "two_fluid_turning_box.toml",
            &[(
                "initial = 0.005",
                "initial = 0.005\ntransport = \"bounded\"\nvirtual_mass = 0.5",
            )],
        );
        c.time.as_mut().unwrap().steps = Some(n);
        c
    };
    let (whole, a, b) = (out("turn_whole"), out("turn_first"), out("turn_second"));
    run(&steps(10), "turn_whole", &whole, |_| {}).unwrap();
    let mut first = steps(5);
    first.run.restart_final = true;
    run(&first, "turn_first", &a, |_| {}).unwrap();
    let mut second = steps(10);
    second.run.restart = Some(a.join("restart.h5"));
    run(&second, "turn_second", &b, |_| {}).unwrap();
    let (_, r1) = table(&whole.join("line_ray.csv"));
    let (_, r2) = table(&b.join("line_ray.csv"));
    for (p, q) in r1.iter().flatten().zip(r2.iter().flatten()) {
        assert!(
            (p - q).abs() < 1e-9 * (1.0 + p.abs()),
            "{p} against {q} after the restart"
        );
    }
}

/// A fifth of a ring of turning water with a turned periodic pair as its
/// sides, in a frame that turns at half the speed of the water, so that the
/// phases cross the sides: the drift of the bubbles is that of the closed
/// box at every angle, next to the sides as in the middle.
#[test]
fn bubbles_cross_the_sides_of_a_turning_sector() {
    let mut text = String::from(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
lower = [0.0, 0.01, 0.0]
upper = [0.005, 0.05, 1.0]
cells = [1, 16, 8]
wedge = 72.0
[fluid]
density = 998.2
viscosity = 1.0e-3
operating_pressure = 101325.0
[initial]
velocity = [0.0, "-20.0*z", "20.0*y"]
pressure = "101325.0 + 0.5*998.2*400.0*(y*y + z*z)"
[[mrf]]
axis = [1.0, 0.0, 0.0]
omega = 10.0
[two_fluid]
surface_tension = 0.072
lift = "none"
wall_lubrication = "none"
initial = 0.005
transport = "bounded"
virtual_mass = 0.5
[two_fluid.gas]
name = "air"
density = 1.2
viscosity = 1.8e-5
diameter = 2.0e-4
[boundary.ymin]
type = "wall"
velocity = [0.0, "-20.0*z", "20.0*y"]
[boundary.ymax]
type = "wall"
velocity = [0.0, "-20.0*z", "20.0*y"]
[boundary.xmin]
type = "symmetry"
[boundary.xmax]
type = "symmetry"
[boundary.zmin]
type = "periodic"
partner = "zmax"
rotation_angle = 72.0
rotation_axis = [1.0, 0.0, 0.0]
[boundary.zmax]
type = "periodic"
[solver]
algorithm = "piso"
outer_iterations = 20
outer_tolerance = 1.0e-8
[time]
scheme = "bdf1"
time_step = 1.0e-3
steps = 40
[verification]
require_convergence = false
"#,
    );
    let angles = [-31.5_f64, 4.5, 31.5];
    for (i, a) in angles.iter().enumerate() {
        let (s, c) = a.to_radians().sin_cos();
        text += &format!(
            "[[output.lines]]\nname = \"ray{i}\"\nfrom = [0.0025, {}, {}]\nto = [0.0025, {}, {}]\npoints = 5\n",
            0.01875 * c,
            0.01875 * s,
            0.02875 * c,
            0.02875 * s
        );
    }
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("turning_sector");
    run(&case, "turning_sector", &dir, |_| {}).unwrap();
    let c = foehncraft_flow::twofluid::TwoFluid::constants(&case).unwrap();
    let mut all = Vec::new();
    for i in 0..angles.len() {
        let (head, rows) = table(&dir.join(format!("line_ray{i}.csv")));
        let col = |n: &str| head.iter().position(|h| h == n).unwrap();
        let (cy, cz) = (col("y"), col("z"));
        let (cv, cw, gv, gw) = (col("v"), col("w"), col("v_gas"), col("w_gas"));
        let mut ray = Vec::new();
        for r in &rows {
            let rad = r[cy].hypot(r[cz]);
            let (ey, ez) = (r[cy] / rad, r[cz] / rad);
            let turn = -r[cv] * ez + r[cw] * ey;
            let inward = -((r[gv] - r[cv]) * ey + (r[gw] - r[cw]) * ez);
            let w = foehncraft_flow::twofluid::terminal_speed(
                &foehncraft_kernels::twofluid::Constants {
                    g: [0.0, -400.0 * rad, 0.0],
                    ..c
                },
            );
            println!(
                "ray {i} r {rad:.4}: water {turn:.6} against {:.6}, inward {inward:.6} against {w:.6}",
                20.0 * rad
            );
            ray.push((turn / (20.0 * rad) - 1.0, inward / w - 1.0, inward));
        }
        all.push(ray);
    }
    for ray in &all {
        for (p, q) in ray.iter().zip(&all[1]) {
            assert!(p.0.abs() < 5e-3 && p.1.abs() < 0.02, "{p:?}");
            assert!((p.2 - q.2).abs() < 1e-4 * q.2, "{p:?} against {q:?}");
        }
    }
}

/// A two-fluid run that starts from the restart file of a steady run of the
/// liquid alone takes its velocity for the bubbles too: after one short
/// step both phases have the developed profile of the channel.
#[test]
fn a_steady_run_of_the_liquid_starts_a_two_fluid_run() {
    if !foehncraft_flow::restart::AVAILABLE {
        return;
    }
    let base = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.05, 0.01, 0.01]
cells = [20, 10, 1]
[fluid]
density = 998.2
viscosity = 0.1
[initial]
velocity = [0.1, 0.0, 0.0]
pressure = 101325.0
[boundary.xmin]
type = "velocity-inlet"
velocity = [0.1, 0.0, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[verification]
require_convergence = false
[[output.lines]]
name = "across"
from = [0.03875, 0.0005, 0.005]
to = [0.03875, 0.0095, 0.005]
points = 10
"#;
    let steady = format!(
        "{base}\n[solver]\nalgorithm = \"simplec\"\nmax_iterations = 200\n[run]\nrestart_final = true\n"
    );
    let (a, b) = (out("steady_liquid"), out("steady_bubbles"));
    let case = FlowCase::from_toml(&steady, &cases()).unwrap();
    run(&case, "steady_liquid", &a, |_| {}).unwrap();
    let bubbles = format!(
        "{base}\n[solver]\nalgorithm = \"piso\"\n[time]\nscheme = \"bdf1\"\ntime_step = 1.0e-6\n\
         steps = 1\n[two_fluid]\nsurface_tension = 0.072\nlift = \"none\"\nwall_lubrication = \"none\"\n\
         initial = 0.01\ntransport = \"bounded\"\nvirtual_mass = 0.5\n[two_fluid.gas]\ndensity = 1.2\n\
         viscosity = 1.8e-5\ndiameter = 1.0e-3\n[two_fluid.inflow.xmin]\nalpha = 0.01\n"
    );
    let mut case = FlowCase::from_toml(&bubbles, &cases()).unwrap();
    case.run.restart = Some(a.join("restart.h5"));
    run(&case, "steady_bubbles", &b, |_| {}).unwrap();
    let (h1, one) = table(&a.join("line_across.csv"));
    let (h2, two) = table(&b.join("line_across.csv"));
    let at = |h: &[String], n: &str| h.iter().position(|x| x == n).unwrap();
    let (u1, u2, g2) = (at(&h1, "u"), at(&h2, "u"), at(&h2, "u_gas"));
    // a profile, not the plug of the inlet
    let peak = one.iter().map(|r| r[u1]).fold(0.0, f64::max);
    assert!(peak > 0.13, "{peak}");
    for (r, s) in one.iter().zip(&two) {
        assert!(
            (r[u1] - s[u2]).abs() < 1e-3 * peak,
            "liquid {} {}",
            r[u1],
            s[u2]
        );
        assert!(
            (r[u1] - s[g2]).abs() < 0.02 * peak,
            "bubbles {} {}",
            r[u1],
            s[g2]
        );
    }
}
