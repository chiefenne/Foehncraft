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
