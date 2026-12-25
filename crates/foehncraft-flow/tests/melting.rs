//! Melting and solidification, stages C1 to C4 (step 41): latent heat on the
//! fixed mesh, the melt that flows, the density change with a free surface and
//! the sharp front, docs/requirements/step41-melting-solidification.md.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::diag;
use foehncraft_flow::scalar::EnergyBalance;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_melting_{name}_{}", std::process::id()))
}

fn parse(text: &str) -> FlowCase {
    FlowCase::from_toml(text, &cases()).unwrap()
}

fn text(file: &str) -> String {
    std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n")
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

/// The Neumann case, 100 cells, steps of 20 s.
fn neumann() -> String {
    let t = with(
        &text("freezing_front_neumann.toml"),
        "[200, 1, 1]",
        "[100, 1, 1]",
    );
    with(&t, "time_step = 5.0", "time_step = 20.0")
}

fn balance(r: &FlowReport) -> &EnergyBalance {
    r.solves
        .last()
        .unwrap()
        .scalars
        .iter()
        .find(|s| s.name == "temperature")
        .unwrap()
        .energy
        .as_ref()
        .unwrap()
}

fn l2(r: &FlowReport) -> f64 {
    let s = &r.solves.last().unwrap().scalars;
    s.iter()
        .find(|s| s.name == "temperature")
        .unwrap()
        .l2
        .unwrap()
}

/// The largest imbalance of the heat of any step.
fn closes(r: &FlowReport) {
    let h = r.solves[0].transient.as_ref().unwrap();
    assert!(h.heat_relative_max.unwrap() < 1e-7, "{h:?}");
}

/// The root of `f` between `a` and `b`.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let up = f(a) > 0.0;
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        if (f(m) > 0.0) == up { a = m } else { b = m }
    }
    0.5 * (a + b)
}

/// erf by its series and erfc by its continued fraction (Abramowitz &
/// Stegun 7.1.6, 7.1.14).
fn erf(x: f64) -> f64 {
    if x.abs() > 3.0 {
        return x.signum() * (1.0 - erfc_large(x.abs()));
    }
    let (mut s, mut t) = (x, x);
    for n in 1..200 {
        t *= 2.0 * x * x / (2.0 * f64::from(n) + 1.0);
        s += t;
    }
    2.0 / std::f64::consts::PI.sqrt() * (-x * x).exp() * s
}

fn erfc_large(x: f64) -> f64 {
    let mut c = x;
    for n in (1..60).rev() {
        c = x + 0.5 * f64::from(n) / c;
    }
    (-x * x).exp() / (c * std::f64::consts::PI.sqrt())
}

/// λ of Neumann's solution: the phase that grows (`c`, `k`, driven by
/// `d` = |T_w − T_m|) from the one that shrinks (`c2`, `k2`, `d2` =
/// |T_0 − T_m|), one density 1000 kg/m³ and L = 3.34e5 J/kg.
fn lambda(c: f64, k: f64, d: f64, c2: f64, k2: f64, d2: f64) -> f64 {
    let (a, a2) = (k / (1e3 * c), k2 / (1e3 * c2));
    let r = (a / a2).sqrt();
    root(
        |l| {
            let n = l * r;
            c * d / 3.34e5 * (-l * l).exp() / erf(l)
                - k2 / k * r * c * d2 / 3.34e5 * (-n * n).exp() / (1.0 - erf(n))
                - l * std::f64::consts::PI.sqrt()
        },
        1e-4,
        3.0,
    )
}

/// The front of the case after 3600 s: the volume that has changed over
/// the cross-section of 1 mm².
fn front(volume: f64) -> f64 {
    volume / 1e-6
}

/// Neumann's freezing front on 50, 100 and 200 cells: the thickness of the
/// ice within 0.5, 0.2 and 0.05 % of the exact one, the temperature error
/// falling at least at first order over the two refinements, and the heat
/// balance closed in every step.
#[test]
fn the_freezing_front_follows_neumann() {
    let base = neumann();
    let exact =
        2.0 * lambda(2100.0, 2.2, 10.0, 4200.0, 0.6, 5.0) * (2.2f64 / 2.1e6 * 3600.0).sqrt();
    assert!((exact - 0.020_363_155).abs() < 1e-8, "{exact}");
    let mut e = Vec::new();
    for (n, band) in [(50, 5e-3), (100, 2e-3), (200, 5e-4)] {
        let t = with(&base, "[100, 1, 1]", &format!("[{n}, 1, 1]"));
        let t = with(&t, "scalar_max_error = 0.05", "scalar_max_error = 0.1");
        let r = run_text(&t, &format!("neumann{n}"));
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        closes(&r);
        let m = &balance(&r).melting;
        assert_eq!(m.len(), 1, "{m:?}");
        assert_eq!(m[0].region, "fluid");
        let x = front(m[0].solid_volume);
        assert!(
            (x / exact - 1.0).abs() < band,
            "{n} cells: {x} against {exact}"
        );
        e.push(l2(&r));
    }
    let order = (e[0] / e[2]).log2() / 2.0;
    assert!(order > 0.9, "order {order}, errors {e:?}");
}

/// Stefan's problem: water at the melting point freezes from the wall,
/// λ e^(λ²) erf(λ) = St/√π; and water that starts there as ice
/// (`initial_liquid_fraction = 0`) stays ice.
#[test]
fn water_at_the_melting_point_freezes_as_stefan() {
    let base = with(&neumann(), "T0 = 278.15 ", "T0 = 273.15 ");
    let st: f64 = 2100.0 * 10.0 / 3.34e5;
    let l = root(
        |l| st / std::f64::consts::PI.sqrt() - l * (l * l).exp() * erf(l),
        1e-4,
        3.0,
    );
    let lam = base
        .lines()
        .find(|l| l.starts_with("lam = "))
        .unwrap()
        .to_string();
    let base = with(&base, &lam, &format!("lam = {l:?}"));
    let r = run_text(&base, "stefan");
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    closes(&r);
    let exact = 2.0 * l * (2.2f64 / 2.1e6 * 3600.0).sqrt();
    let x = front(balance(&r).melting[0].solid_volume);
    assert!((x / exact - 1.0).abs() < 3e-3, "{x} against {exact}");
    // the same start as ice: no water anywhere, and no latent heat
    let ice = with(
        &base,
        "[initial]\n",
        "[energy.melting]\ninitial_liquid_fraction = 0.0\n\n[initial]\n",
    );
    let ice = with(&ice, "end_time = 3600.0", "end_time = 200.0");
    let r = run_text(&with(&ice, "scalar_max_error = 0.05", ""), "stefan_ice");
    let b = balance(&r);
    assert!(b.melting[0].liquid_fraction == 0.0, "{b:?}");
    assert!(b.latent_storage.unwrap().abs() < 1e-15, "{b:?}");
}

/// Ice that melts as a solid region: a hot wall against a block of ice at
/// −5 °C, with Neumann's solution of the phases exchanged; the last tenth
/// of the bar is a fluid that does not melt, for the case needs one.
#[test]
fn a_solid_region_melts_as_neumann() {
    let base = neumann();
    let l = lambda(4200.0, 0.6, 20.0, 2100.0, 2.2, 5.0);
    let t = with(
        &base,
        "cells = [100, 1, 1]",
        "cells = [100, 1, 1]\nzones = [{ name = \"ice\", lower = [0.0, 0.0, 0.0], upper = \
         [0.09, 0.001, 0.001] }]",
    );
    let t = with(
        &t,
        "[fluid]\nmaterial = \"water-constant\"\n",
        "[fluid]\ndensity = 1000.0\nviscosity = 1e-3\nspecific_heat = 2100.0\n\
         conductivity = 2.2\n\n[regions.ice]\nkind = \"solid\"\nzones = [\"ice\"]\n\
         material = \"water-constant\"\n",
    );
    let t = with(&t, "Tw = 263.15", "Tw = 293.15");
    let t = with(&t, "T0 = 278.15", "T0 = 268.15");
    let at = t.find("exact = ").unwrap();
    let end = at + t[at..].find('\n').unwrap() + 1;
    let t = format!("{}{}", &t[..at], &t[end..]);
    let r = run_text(&with(&t, "scalar_max_error = 0.05", ""), "ice_block");
    closes(&r);
    let m = &balance(&r).melting;
    assert_eq!(m.len(), 1, "{m:?}");
    assert_eq!(m[0].region, "ice");
    let exact = 2.0 * l * (0.6f64 / 4.2e6 * 3600.0).sqrt();
    let x = front(m[0].liquid_volume);
    assert!((x / exact - 1.0).abs() < 5e-3, "{x} against {exact}");
}

/// An alloy that freezes between solidus and liquidus, with one c_p and k:
/// three erf profiles (the change adds L/(T_l − T_s) to c_p), the exact
/// temperature to a few thousandths of a kelvin on 400 cells, and an order
/// above 1.5 over two refinements (one refinement alone says little: the
/// error depends on where in its cell each kink of the profile lies).
#[test]
fn a_melting_range_follows_its_similarity_solution() {
    let (c, k, latent) = (1000.0, 20.0, 1.0e5);
    let (tw, ts, tl, t0) = (700.0, 800.0, 840.0, 860.0);
    let a: f64 = k / (1e3 * c);
    let am = k / (1e3 * (c + latent / (tl - ts)));
    let q = (a / am).sqrt();
    // in the mush T = ts + (tl − ts) (erf(q η) − erf(q λs))/(erf(q λl) − erf(q λs))
    let slope = |ls: f64, ll: f64| (tl - ts) * q / (erf(q * ll) - erf(q * ls));
    // λl from the slope at the liquidus for a given λs
    let of = |ls: f64| {
        root(
            |ll| {
                slope(ls, ll) * (-(q * ll).powi(2)).exp()
                    - (t0 - tl) * (-ll * ll).exp() / (1.0 - erf(ll))
            },
            ls + 1e-9,
            3.0,
        )
    };
    let ls = root(
        |ls| (ts - tw) * (-ls * ls).exp() / erf(ls) - slope(ls, of(ls)) * (-(q * ls).powi(2)).exp(),
        1e-3,
        1.5,
    );
    let ll = of(ls);
    let t = neumann();
    let t = with(
        &t,
        "specific_heat = 4200.0\nconductivity = 0.6",
        "specific_heat = 1000.0\nconductivity = 20.0",
    );
    let t = with(
        &t,
        "temperature = 273.15\nlatent_heat = 3.34e5\nsolid = { specific_heat = 2100.0, conductivity = 2.2 }",
        "solidus = 800.0\nliquidus = 840.0\nlatent_heat = 1.0e5",
    );
    let t = with(&t, "T0 = 278.15", "T0 = 860.0");
    let t = with(&t, "Tw = 263.15", "Tw = 700.0");
    let at = t.find("exact = ").unwrap();
    let end = at + t[at..].find('\n').unwrap() + 1;
    let (es, el) = (erf(q * ls), erf(q * ll));
    let exact = format!(
        "exact = \"if(x < {ls:?} * 2 * sqrt({a:?} * t), 700 + 100 * erf(x / (2 * sqrt({a:?} * t))) \
         / erf({ls:?}), if(x < {ll:?} * 2 * sqrt({a:?} * t), 800 + 40 * (erf(x / (2 * sqrt({am:?} * \
         t))) - {es:?}) / ({:?}), 860 - 20 * (1 - erf(x / (2 * sqrt({a:?} * t)))) / (1 - \
         erf({ll:?}))))\"\n",
        el - es
    );
    let t = format!("{}{exact}{}", &t[..at], &t[end..]);
    let t = with(
        &t,
        "time_step = 20.0\nend_time = 3600.0",
        "time_step = 0.02\nend_time = 10.0",
    );
    let run_n = |n: usize| {
        let t = with(&t, "[100, 1, 1]", &format!("[{n}, 1, 1]"));
        let t = with(&t, "scalar_max_error = 0.05", "scalar_max_error = 0.5");
        let r = run_text(&t, &format!("range{n}"));
        assert!(r.failures.is_empty(), "{:?}", r.failures);
        closes(&r);
        let solid = front(balance(&r).melting[0].solid_volume);
        let s = 2.0 * (a * 10.0).sqrt();
        assert!(
            solid > s * ls && solid < s * ll,
            "{solid} {} {}",
            s * ls,
            s * ll
        );
        l2(&r)
    };
    let (e1, e2) = (run_n(100), run_n(400));
    let order = (e1 / e2).log2() / 2.0;
    assert!(e2 < 0.05 && order > 1.5, "order {order}, errors {e1}, {e2}");
}

/// Wax between aluminium fins, 40 s: a mush beside a metal 1000 times more
/// conductive; the heat balance closes, the metal keeps its latent-free
/// balance and the liquid grows.
#[test]
fn wax_melts_along_fins() {
    let t = with(
        &text("wax_fins_melting.toml"),
        "end_time = 900.0",
        "end_time = 40.0",
    );
    let r = run_text(&with(&t, "[180, 80, 1]", "[90, 40, 1]"), "fins");
    closes(&r);
    let b = balance(&r);
    assert_eq!(b.melting.len(), 1, "{b:?}");
    assert!(b.melting[0].liquid_fraction > 0.05, "{b:?}");
    assert!(b.latent_storage.unwrap() > 0.0, "{b:?}");
}

/// Water past a layer of ice (stage C2), 200 s from 4.0 mm of ice in the
/// exact channel: the flow rate is that of the channel the ice leaves,
/// within the cell the wall is smeared over, and closer on the finer mesh;
/// a drag a hundred times larger changes it by less than a cell does.
#[test]
fn water_flows_past_the_ice() {
    let base = with(
        &text("freezing_channel.toml"),
        "end_time = 2000.0",
        "end_time = 200.0",
    );
    let flow = |n: usize, drag: &str| {
        let t = with(&base, "[80, 8, 1]", &format!("[{n}, 8, 1]"));
        let t = with(
            &t,
            "latent_heat = 3.34e5\n",
            &format!("latent_heat = 3.34e5\ndrag = {drag}\n"),
        );
        let r = run_text(&t, &format!("channel_{n}_{drag}"));
        closes(&r);
        let b = &balance(&r).melting[0];
        // the water of the channel of 10 mm by 10 mm by 1 mm: its gap, and
        // the kinetic energy ½ ρ (F/2μ)² b⁵/30 of Poiseuille's profile
        let gap = b.liquid_volume / 1e-5;
        let exact = 0.5 * 1e3 * (20.0f64 / 3.6e-3).powi(2) * gap.powi(5) / 30.0 * 1e-5;
        let k = r.solves[0]
            .balance
            .as_ref()
            .unwrap()
            .last
            .kinetic_energy
            .energy;
        println!(
            "{n} cells, drag {drag}: gap {gap:.4e} m, energy {}",
            k / exact
        );
        (gap, k / exact)
    };
    let (coarse, fine, stiff) = (flow(40, "1e6"), flow(80, "1e6"), flow(80, "1e8"));
    assert!((coarse.1 - 1.0).abs() < 0.15, "{coarse:?}");
    assert!((fine.1 - 1.0).abs() < 0.08, "{fine:?}");
    assert!((fine.1 - 1.0).abs() < (coarse.1 - 1.0).abs(), "{fine:?}");
    assert!((stiff.1 - fine.1).abs() < 0.08, "{stiff:?}");
}

/// Octadecane beside a warm wall (stage C2), on a coarse mesh to 3000 s
/// (until about 1500 s conduction through the film leads): convection
/// melts more at the top than at the bottom, the solid stands still, and
/// the heat of every step closes with the flow.
#[test]
fn convection_melts_the_top_first() {
    let t = with(
        &text("octadecane_melting.toml"),
        "[50, 160, 1]",
        "[25, 40, 1]",
    );
    let t = with(&t, "time_step = 0.5", "time_step = 2.0");
    let t = with(&t, "end_time = 12000.0", "end_time = 3000.0");
    let r = run_text(&t, "octadecane");
    closes(&r);
    let still = run_text(
        &with(&t, "[0.0, -9.81, 0.0]", "[0.0, -1e-9, 0.0]"),
        "conduction",
    );
    let f = |r: &FlowReport| balance(r).melting[0].liquid_fraction;
    println!("liquid {} with the flow, {} without", f(&r), f(&still));
    assert!(f(&r) > 1.3 * f(&still), "{} {}", f(&r), f(&still));
}

/// `text` with the sharp front (stage C4).
fn sharp(text: &str) -> String {
    if text.contains("[energy.melting]\n") {
        return with(
            text,
            "[energy.melting]\n",
            "[energy.melting]\nfront = \"sharp\"\n",
        );
    }
    with(
        text,
        "[initial]\n",
        "[energy.melting]\nfront = \"sharp\"\n\n[initial]\n",
    )
}

/// Neumann's front by both methods on 25, 100 and 400 cells per 100 mm (a
/// bar of 200 mm: at 100 mm its insulated end is felt in the fourth digit):
/// the sharp front has at most half the error of the enthalpy method on
/// each mesh, and it falls with an order above 1.4.
#[test]
fn the_sharp_front_follows_neumann_closer() {
    let base = with(
        &neumann(),
        "upper = [0.1, 0.001, 0.001]",
        "upper = [0.2, 0.001, 0.001]",
    );
    let base = with(&base, "scalar_max_error = 0.05", "scalar_max_error = 0.2");
    let exact =
        2.0 * lambda(2100.0, 2.2, 10.0, 4200.0, 0.6, 5.0) * (2.2f64 / 2.1e6 * 3600.0).sqrt();
    let mut e = Vec::new();
    for n in [50, 200, 800] {
        let t = with(&base, "[100, 1, 1]", &format!("[{n}, 1, 1]"));
        let t = with(&t, "time_step = 20.0", "time_step = 10.0");
        let r = run_text(&sharp(&t), &format!("sharp{n}"));
        closes(&r);
        let x = front(balance(&r).melting[0].solid_volume);
        let blunt = l2(&run_text(&t, &format!("blunt{n}")));
        println!(
            "{n} cells: ice {x} of {exact}, L2 {} sharp, {blunt}",
            l2(&r)
        );
        assert!((x / exact - 1.0).abs() < 1e-3, "{x} against {exact}");
        assert!(l2(&r) < 0.5 * blunt, "{} {blunt}", l2(&r));
        e.push(l2(&r));
    }
    let order = (e[0] / e[2]).log2() / 4.0;
    assert!(order > 1.4, "order {order}, errors {e:?}");
}

/// A steady front anywhere inside a cell: 0.4 mm of ice on a steel plate in
/// cells of 1 mm, where the conduction through plate, ice and water is the
/// same. The enthalpy method can only stop at a whole cell there.
#[test]
fn the_sharp_front_rests_inside_a_cell_at_a_plate() {
    let t = with(
        &neumann(),
        "upper = [0.1, 0.001, 0.001]\ncells = [100, 1, 1]",
        "upper = [0.012, 0.001, 0.001]\ncells = [12, 1, 1]\nzones = [{ name = \"plate\", lower = \
         [0.0, 0.0, 0.0], upper = [0.002, 0.001, 0.001] }]",
    );
    let t = with(
        &t,
        "[constants]\n",
        "[regions.plate]\nkind = \"solid\"\nzones = [\"plate\"]\nmaterial = \"steel\"\n\n\
         [materials.steel]\nkind = \"solid\"\ndensity = 7800.0\nspecific_heat = 500.0\n\
         conductivity = 20.0\n\n[constants]\n",
    );
    let s = 4e-4;
    let q = 0.6 * 10.0 / (0.01 - s);
    let cold = 273.15 - q * (0.002 / 20.0 + s / 2.2);
    let t = with(&t, "Tw = 263.15", &format!("Tw = {cold:?}"));
    let t = with(&t, "heat_flux = 0.0", "temperature = 283.15");
    let t = with(
        &t,
        "initial = \"T0\"",
        "initial = \"273.15 + 10 * max(x - 0.002, 0) / 0.01\"",
    );
    let at = t.find("exact = ").unwrap();
    let end = at + t[at..].find('\n').unwrap() + 1;
    let t = format!("{}{}", &t[..at], &t[end..]);
    let t = with(&t, "scalar_max_error = 0.05", "");
    let t = with(&t, "end_time = 3600.0", "end_time = 6000.0");
    let r = run_text(&sharp(&t), "plate");
    closes(&r);
    let x = front(balance(&r).melting[0].solid_volume);
    println!("ice {x} of {s}");
    assert!((x / s - 1.0).abs() < 1e-3, "{x} against {s}");
}

/// The channel of `water_flows_past_the_ice` with the sharp front: the
/// melt feels the ice where it is, not a cell further. It starts near the
/// end of the growth, at 6.3 mm of ice: while the ice grows by 3 μm/s the
/// flow lags the front by some 10 μm, 1 % of the kinetic energy.
#[test]
fn the_melt_feels_the_sharp_front_where_it_is() {
    let base = with(
        &sharp(&text("freezing_channel.toml")),
        "end_time = 2000.0",
        "end_time = 200.0",
    );
    let base = with(
        &base,
        "if(x < 0.004, 268.15 + 1250 * x, 273.15 + 10 * (x - 0.004) / 0.006)",
        "if(x < 0.0063, 268.15 + 5 * x / 0.0063, 273.15 + 10 * (x - 0.0063) / 0.0037)",
    );
    for (n, band) in [(40, 0.03), (80, 0.01)] {
        let t = with(&base, "[80, 8, 1]", &format!("[{n}, 8, 1]"));
        let r = run_text(&t, &format!("sharp_channel_{n}"));
        closes(&r);
        let gap = balance(&r).melting[0].liquid_volume / 1e-5;
        let exact = 0.5 * 1e3 * (20.0f64 / 3.6e-3).powi(2) * gap.powi(5) / 30.0 * 1e-5;
        let k = r.solves[0].balance.as_ref().unwrap();
        let k = k.last.kinetic_energy.energy / exact;
        println!("{n} cells: gap {gap:.4e} m, energy {k}");
        assert!((k - 1.0).abs() < band, "{k}");
    }
}

/// Melt at its melting point freezes on a cold wall: nothing drives it,
/// however cold the solid gets. (The buoyancy of the solid, ten times that
/// of the warm melt in the case, must not reach the melt beside it.)
#[test]
fn cold_solid_does_not_move_the_melt() {
    let t = text("octadecane_melting.toml");
    let t = with(&t, "[50, 160, 1]", "[25, 40, 1]");
    let t = with(&t, "initial = 300.15", "initial = 301.15");
    let t = with(&t, "temperature = 311.15", "temperature = 201.15");
    let t = with(&t, "time_step = 0.5", "time_step = 2.0");
    let t = with(&t, "end_time = 12000.0", "end_time = 400.0");
    let r = run_text(&t, "cold_solid");
    let solid = 1.0 - balance(&r).melting[0].liquid_fraction;
    let k = &r.solves[0].balance.as_ref().unwrap().last.kinetic_energy;
    println!("solid {solid}, kinetic energy {:e} J", k.energy);
    assert!(solid > 0.1, "{solid}");
    // (820 kg/m³, 2.5e-6 m³: a mean speed of 1e-8 m/s)
    assert!(k.energy < 1e-19, "{:e} J", k.energy);
}

/// Ten steps against five and five from the restart file: the same bits.
#[cfg(feature = "hdf5")] // restart files are HDF5
#[test]
fn a_restart_continues_the_front_bit_identically() {
    for (name, base) in [
        (
            "restart_front",
            with(&neumann(), "end_time = 3600.0", "end_time = 200.0"),
        ),
        (
            "restart_fins",
            with(
                &with(
                    &text("wax_fins_melting.toml"),
                    "end_time = 900.0",
                    "end_time = 50.0",
                ),
                "[180, 80, 1]",
                "[90, 40, 1]",
            ),
        ),
        (
            "restart_channel",
            with(
                &text("freezing_channel.toml"),
                "end_time = 2000.0",
                "end_time = 40.0",
            ),
        ),
        (
            "restart_sharp",
            with(
                &sharp(&text("freezing_channel.toml")),
                "end_time = 2000.0",
                "end_time = 40.0",
            ),
        ),
    ] {
        let whole = parse(&base);
        let end = whole.time.as_ref().unwrap().end_time;
        let (a, b, c) = (
            out(name),
            out(&format!("{name}_b")),
            out(&format!("{name}_c")),
        );
        let r = run(&whole, name, &a, |_| {}).unwrap();
        let mut first = whole.clone();
        first.time.as_mut().unwrap().end_time = end.map(|x| 0.5 * x);
        first.run.restart_final = true;
        run(&first, name, &b, |_| {}).unwrap();
        let mut second = whole.clone();
        second.run.restart = Some(b.join("restart.h5"));
        let s = run(&second, name, &c, |_| {}).unwrap();
        for d in [a, b, c] {
            let _ = std::fs::remove_dir_all(&d);
        }
        assert_eq!(balance(&r).melting, balance(&s).melting, "{name}");
        assert_eq!(balance(&r).storage, balance(&s).storage, "{name}");
        let k = |r: &FlowReport| {
            r.solves[0]
                .balance
                .as_ref()
                .unwrap()
                .last
                .kinetic_energy
                .energy
        };
        assert_eq!(k(&r), k(&s), "{name}");
    }
}

/// The last value of a column of a CSV file of the run.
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

/// Water that freezes from its bottom below air, with ice lighter than
/// water: the ice of Neumann's solution, and the surface rises by the
/// volume that the ice takes in excess of its water.
#[test]
fn a_freezing_column_lifts_its_surface() {
    let base = text("freezing_column.toml");
    let mut error = Vec::new();
    for (cells, dt, steps) in [(50, 4.0, 218), (100, 2.0, 435)] {
        let t = with(&base, "[1, 200, 1]", &format!("[1, {cells}, 1]"));
        let t = with(&t, "time_step = 1.0", &format!("time_step = {dt:.1}"));
        let t = with(&t, "steps = 870", &format!("steps = {steps}"));
        let dir = out(&format!("column_{cells}"));
        let r = run(&parse(&t), "column", &dir, |_| {}).unwrap();
        // the exact front s = 2 λ √(a t) of the case
        let time = last(&dir, "melting.csv", "time");
        let s = 2.0 * 0.165_540_274_891_017_39 * (2.2 / (917.0 * 2100.0) * time).sqrt();
        let area = 1e-6;
        let ice = last(&dir, "melting.csv", "fluid_solid_volume") / area;
        let water = last(&dir, "melting.csv", "fluid_liquid_volume") / area;
        let top = last(&dir, "vof.csv", "volume") / area;
        error.push([l2(&r), (ice - s).abs()]);
        assert!((ice - s).abs() < 0.01 * s, "ice {ice} exact {s}");
        // the surface stands over the ice and the water, and the mass is
        // that of the start: 78 mm of water and 2 mm of ice
        assert!((top - ice - water).abs() < 2e-5, "{top} {ice} {water}");
        let start = last_start(&dir);
        let mass = 917.0 * ice + 1000.0 * water;
        assert!((mass / start - 1.0).abs() < 1e-3, "{mass} {start}");
        let _ = std::fs::remove_dir_all(&dir);
    }
    eprintln!("{error:?}");
    assert!(error[1][0] < 0.04, "{error:?}");
    assert!(error[1][0] < 0.6 * error[0][0], "{error:?}");
}

/// The mass per area (kg/m²) after the first step of `melting.csv`.
fn last_start(dir: &Path) -> f64 {
    let t = std::fs::read_to_string(dir.join("melting.csv")).unwrap();
    let mut lines = t.lines().filter(|l| !l.starts_with('#'));
    let names: Vec<&str> = lines.next().unwrap().split(',').collect();
    let row: Vec<f64> = lines
        .next()
        .unwrap()
        .split(',')
        .map(|v| v.parse().unwrap())
        .collect();
    let at = |n: &str| row[names.iter().position(|c| *c == n).unwrap()] / 1e-6;
    917.0 * at("fluid_solid_volume") + 1000.0 * at("fluid_liquid_volume")
}

/// Ice as heavy as water: nothing moves, and the surface stays. (The case
/// starts without the hydrostatic pressure: the first steps shake the
/// column by a few micrometres per second and the volume by 1e-8, and the
/// motion is gone after 80 steps.)
#[test]
fn ice_of_the_density_of_water_moves_nothing() {
    let t = with(
        &text("freezing_column.toml"),
        "density = 917.0",
        "density = 1000.0",
    );
    let t = with(&t, "[1, 200, 1]", "[1, 50, 1]");
    let t = with(&t, "steps = 870", "steps = 80");
    let dir = out("same_density");
    let r = run(&parse(&t), "same_density", &dir, |_| {}).unwrap();
    let top = last(&dir, "vof.csv", "volume") / 1e-6;
    let _ = std::fs::remove_dir_all(&dir);
    assert!((top - 0.08).abs() < 2e-9, "{top}");
    let k = &r.solves[0].balance.as_ref().unwrap().last.kinetic_energy;
    assert!(k.energy < 1e-15, "{}", k.energy);
}

/// Ten steps of the column against five and five from the restart file:
/// the volume that freezing still owes the surface is in the file.
#[cfg(feature = "hdf5")] // restart files are HDF5
#[test]
fn a_restart_continues_the_rising_surface_bit_identically() {
    use foehncraft_flow::restart;
    let t = with(&text("freezing_column.toml"), "[1, 200, 1]", "[1, 50, 1]");
    let t = with(&t, "steps = 870", "steps = 10");
    let (a, b) = (out("column_whole"), out("column_second"));
    let mut whole = parse(&t);
    whole.run.restart_at = vec![5];
    run(&whole, "column", &a, |_| {}).unwrap();
    let mut second = parse(&t);
    second.run.restart = Some(a.join("restart_000005.h5"));
    run(&second, "column", &b, |_| {}).unwrap();
    let [x, y] = [&a, &b].map(|d| restart::read(&d.join("restart.h5")).unwrap());
    assert!(x.state.u.y.iter().any(|v| *v != 0.0));
    let same = x.state.u.x == y.state.u.x && x.state.u.y == y.state.u.y;
    assert!(same, "the velocity differs");
    assert_eq!(x.state.scalars, y.state.scalars);
    let volume = |d: &Path| last(d, "vof.csv", "volume");
    assert_eq!(volume(&a), volume(&b));
    for d in [a, b] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// Water through a cold pipe: the heat that a laminar flow gives to the
/// wall per length does not depend on the radius that the ice leaves
/// (Graetz), so the steady ice follows from ln(R₀/R) =
/// k_s (T_m − T_w)/(k_l (T_in − T_m) G(ξ)) (Zerkle & Sunderland 1968). The
/// mean of (R/R₀)² over the pipe is 0.4837. The jump of the wall temperature
/// at the inlet must not drive a cell out of its bounds.
#[cfg(feature = "hdf5")] // restart files are HDF5
#[test]
fn ice_in_a_pipe_rests_where_graetz_says() {
    let t = with(
        &text("freezing_pipe.toml"),
        "cells = [100, 40, 1]",
        "cells = [50, 20, 1]",
    );
    let dir = out("freezing_pipe");
    run(&parse(&t), "freezing_pipe", &dir, |_| {}).unwrap();
    let left = last(&dir, "melting.csv", "fluid_liquid_fraction");
    let r = foehncraft_flow::restart::read(&dir.join("restart.h5")).unwrap();
    let liquid = |s: &&foehncraft_flow::scalar::ScalarState| s.name == "liquid_fraction";
    let f = &r.state.scalars.iter().find(liquid).unwrap().phi;
    let _ = std::fs::remove_dir_all(&dir);
    let (low, high) = (f.iter()).fold((1.0f64, 0.0f64), |(a, b), &x| (a.min(x), b.max(x)));
    // (ice at -2 °C that starts to melt lacks its sensible heat: c 2 K/L)
    assert!(low > -0.127 && high < 1.0 + 1e-9, "f from {low} to {high}");
    println!("open {left}");
    // (9.6 % on 20 cells over the radius, 3.5 % on 40: gallery 516)
    assert!((left / 0.4837 - 1.0).abs() < 0.11, "{left}");
}

/// What the free surface does not have yet.
#[test]
fn a_freezing_phase_refuses_what_it_does_not_have() {
    let base = text("freezing_column.toml");
    let code = |t: &str| {
        let e = FlowCase::from_toml(t, &cases()).err().unwrap();
        diag::of_error(&e).code.to_string()
    };
    for (a, b, want) in [
        ("density = 917.0", "density = 300.0", "MEL001"),
        (
            "[solver]\n",
            "[energy.melting]\nfront = \"sharp\"\n\n[solver]\n",
            "MEL002",
        ),
    ] {
        assert_eq!(code(&with(&base, a, b)), want, "{a} -> {b}");
    }
}

/// What does not melt yet, and values that do not fit, are refused with
/// their code.
#[test]
fn melting_refuses_what_it_does_not_have() {
    let code = |t: &str| {
        let e = match FlowCase::from_toml(t, &cases()) {
            Err(e) => e,
            Ok(c) => run(&c, "refused", &out("refused"), |_| {}).err().unwrap(),
        };
        diag::of_error(&e).code.to_string()
    };
    let base = neumann();
    for (a, b, want) in [
        ("latent_heat = 3.34e5", "latent_heat = 0.0", "MEL001"),
        ("temperature = 273.15\n", "", "MEL001"),
        (
            "temperature = 273.15\n",
            "solidus = 280.0\nliquidus = 270.0\n",
            "MEL001",
        ),
        (
            "[initial]\n",
            "[energy.melting]\ntolerance = 0.0\n\n[initial]\n",
            "MEL001",
        ),
        (
            "temperature = 273.15\n",
            "temperature = 273.15\ndrag = 1e6\ndendrite_spacing = 1e-4\n",
            "MEL001",
        ),
        (
            "[initial]\n",
            "[turbulence]\nmodel = \"k-omega-sst\"\n\n[initial]\n",
            "MEL002",
        ),
        ("scheme = \"bdf2\"", "scheme = \"rk3\"", "MEL002"),
    ] {
        assert_eq!(code(&with(&base, a, b)), want, "{a} -> {b}");
    }
    let range = with(
        &sharp(&base),
        "temperature = 273.15\n",
        "solidus = 270.0\nliquidus = 274.0\n",
    );
    assert_eq!(code(&range), "MEL001");
    let at = base.find("[time]").unwrap();
    let end = base.find("[solver.energy]").unwrap();
    let steady = format!("{}{}", &base[..at], &base[end..]);
    let steady = with(&steady, "exact = ", "source = 0.0 #");
    assert_eq!(
        code(&with(&steady, "scalar_max_error = 0.05", "")),
        "MEL002"
    );
}
