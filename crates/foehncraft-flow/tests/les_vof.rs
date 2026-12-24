//! Large-eddy simulation of two fluids by the volume of fluid (step 38,
//! LM3): the one-equation model, the subgrid terms of the interface, their
//! conservation and limits, the restart, and what `[les]` refuses.

#![cfg(feature = "hdf5")]

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use foehncraft_flow::restart::{Restart, read};
use std::path::{Path, PathBuf};

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_les_vof_{name}_{}", std::process::id()))
}

/// A periodic box of side 1 of a heavy and a light fluid at a plane with
/// a wavy velocity: `les` the `[les]` tables, `more` others.
fn box_of_two(les: &str, velocity: &str, sigma: f64, more: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [1.0, 1.0, 1.0]
cells = [12, 12, 12]
[fluid]
density = 1.0
viscosity = 1e-3
[vof]
surface_tension = {sigma}
[[vof.phase]]
name = "heavy"
density = 10.0
viscosity = 5e-3
[[vof.phase]]
name = "light"
density = 1.0
viscosity = 1e-3
[[vof.region]]
shape = "box"
lower = [-1.0, 0.22, -1.0]
upper = [2.0, 0.71, 2.0]
[initial]
velocity = {velocity}
{les}
[boundary.xmin]
type = "periodic"
partner = "xmax"
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "periodic"
partner = "ymax"
[boundary.ymax]
type = "periodic"
[boundary.zmin]
type = "periodic"
partner = "zmax"
[boundary.zmax]
type = "periodic"
[solver]
algorithm = "piso"
rhie_chow = "transient"
outer_iterations = 2
[solver.pressure]
tolerance = 1e-12
[solver.momentum]
tolerance = 1e-12
[output]
fields_every = 0
[verification]
require_convergence = false
{more}
"#
    )
}

const WAVE: &str = r#"["0.3 + sin(2*pi*y)*cos(2*pi*z)", "0.6*sin(2*pi*x)*cos(2*pi*z)", "0.4*sin(2*pi*x)*sin(2*pi*y)"]"#;

const ALL: &str = r#"
[les]
model = "k-equation"
[les.interface]
volume_fraction_flux = "scale-similarity"
surface_tension = "scale-similarity"
damping = 1.0
damping_side = "light"
"#;

const TIME: &str = "[time]\nscheme = \"bdf2\"\ntime_step = 5e-3\nsteps = 1\n";

fn to_step(text: &str, name: &str, steps: usize, from: Option<&Path>) -> (PathBuf, Restart) {
    let mut c = FlowCase::from_toml(text, &std::env::temp_dir()).unwrap();
    c.time.as_mut().unwrap().steps = Some(steps);
    c.run.restart = from.map(Path::to_path_buf);
    let dir = out(name);
    run(&c, name, &dir, |_| {}).unwrap();
    let r = read(&dir.join("restart.h5")).unwrap();
    (dir, r)
}

fn alpha(r: &Restart) -> &[f64] {
    let v = &r.vof.as_ref().unwrap().cells;
    &v.iter().find(|(k, _)| k == "alpha").unwrap().1
}

fn rows(dir: &Path, file: &str) -> (Vec<String>, Vec<Vec<f64>>) {
    let text = std::fs::read_to_string(dir.join(file)).unwrap();
    let mut l = text.lines().filter(|l| !l.starts_with('#'));
    let head = l.next().unwrap().split(',').map(str::to_string).collect();
    let rows = l
        .map(|l| l.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    (head, rows)
}

/// Every subgrid term together: α stays between 0 and 1, both volumes and
/// the momentum are kept, and the run writes the integrals.
#[test]
fn the_subgrid_terms_keep_volume_and_momentum() {
    for flux in ["scale-similarity", "bimodal"] {
        let les = ALL.replacen("scale-similarity", flux, 1);
        let text = box_of_two(&les, WAVE, 0.05, TIME);
        let name = format!("keep_{flux}");
        let (_, start) = to_step(&text, &format!("{name}_1"), 1, None);
        let (dir, end) = to_step(&text, &name, 20, None);
        let none = box_of_two("[les]\nmodel = \"sigma\"\n", WAVE, 0.05, TIME);
        let (_, plain) = to_step(&none, &format!("{name}_plain"), 20, None);
        let v = 1.0 / 1728.0;
        let volume = |r: &Restart| alpha(r).iter().sum::<f64>() * v;
        let momentum = |r: &Restart| {
            let u = &r.state.u;
            [&u.x, &u.y, &u.z].map(|u| {
                (alpha(r).iter().zip(u))
                    .map(|(a, u)| (a * 10.0 + (1.0 - a)) * u * v)
                    .sum::<f64>()
            })
        };
        let (lo, hi) = alpha(&end)
            .iter()
            .fold((1.0f64, 0.0f64), |(l, h), &a| (l.min(a), h.max(a)));
        assert!(lo >= 0.0 && hi <= 1.0, "{flux}: alpha in [{lo}, {hi}]");
        let (_, vof) = rows(&dir, "vof.csv");
        let clipped = vof.last().unwrap()[4];
        let dv = volume(&end) + clipped - volume(&start);
        assert!(dv.abs() < 1e-10, "{flux}: volume changed by {dv:e}");
        // the closures move α: another field than without them
        let moved = (alpha(&end).iter().zip(alpha(&plain)))
            .map(|(a, b)| (a - b).abs() * v)
            .sum::<f64>();
        assert!(moved > 1e-4, "{flux}: the subgrid flux moved {moved:e}");
        // the momentum of a periodic box without gravity
        let (a, b, c) = (momentum(&start), momentum(&end), momentum(&plain));
        eprintln!("{flux}: momentum {a:?} -> {b:?} (without: {c:?}), moved {moved:e}");
        for d in 0..3 {
            assert!((a[d] - b[d]).abs() < 0.02, "{flux}: momentum {a:?} {b:?}");
        }
        let (head, l) = rows(&dir, "les_interface.csv");
        assert_eq!(head[2], "interface_area");
        let last = l.last().unwrap();
        // two planes of 1 m² that the flow stretches
        assert!(last[2] > 1.9 && last[2] < 4.0, "area {}", last[2]);
        assert!((last[3] - 0.05 * last[2]).abs() < 1e-12);
        assert!(last[4] > 0.0 && last[5] != 0.0);
    }
}

/// Two fluids that move with one velocity have no subgrid motion: the terms
/// vanish to round-off.
#[test]
fn a_uniform_stream_has_no_subgrid_flux() {
    let u = "[0.5, 0.8, 0.1]";
    let les = "[les]\nmodel = \"sigma\"\n[les.interface]\n\
               volume_fraction_flux = \"scale-similarity\"\n";
    let (_, r) = to_step(&box_of_two(les, u, 0.0, TIME), "uniform", 10, None);
    let j = &r.vof.as_ref().unwrap().faces;
    let j = &j.iter().find(|(k, _)| k == "subgrid_flux").unwrap().1;
    let j = j.iter().fold(0.0f64, |m, j| m.max(j.abs()));
    let w = (r.state.u.y.iter()).fold(0.0f64, |m, u| m.max((u - 0.8).abs()));
    eprintln!("uniform stream: J {j:e}, u_y off by {w:e}");
    // (against the flux 0.8/144 of the stream through a face)
    assert!(j < 1e-9 && w < 1e-6, "J {j:e}, u_y off by {w:e}");
}

/// k of a fluid at rest only dissipates: dk/dt = −C_ε k^{3/2}/Δ, with the
/// solution k₀/(1 + C_ε √k₀ t/(2Δ))²; of second order in the time step.
#[test]
fn k_at_rest_decays_as_its_equation_says() {
    let error = |steps: usize| {
        let time = format!(
            "[time]\nscheme = \"bdf2\"\ntime_step = {}\nsteps = 1\n",
            0.2 / steps as f64
        );
        let les = "[les]\nmodel = \"k-equation\"\n[les.k_equation]\ninitial = 0.5\n";
        let text = box_of_two(les, "[0.0, 0.0, 0.0]", 0.0, &time)
            .replace("outer_iterations = 2", "outer_iterations = 8")
            .replace("rhie_chow", "outer_tolerance = 1e-30\nrhie_chow");
        let (_, r) = to_step(&text, &format!("decay_{steps}"), steps, None);
        let [k, _] = r.les_k.unwrap();
        let x = 1.0 + 1.048 * 0.5f64.sqrt() * 0.2 * 12.0 / 2.0;
        let exact = 0.5 / (x * x);
        let (lo, hi) = k
            .iter()
            .fold((f64::MAX, 0.0f64), |(l, h), &k| (l.min(k), h.max(k)));
        // (the tolerance of the linear solves)
        assert!(hi - lo < 1e-7, "k in [{lo}, {hi}]");
        k[0] / exact - 1.0
    };
    let (a, b) = (error(20), error(40));
    eprintln!("decay of k: error {a:.3e}, {b:.3e}");
    assert!(b.abs() < 2e-3 && a / b > 3.0, "errors {a:e} {b:e}");
}

/// A run stopped and continued is the run without the stop, bit for bit: α,
/// k, the subgrid fluxes of the last step (which the explicit half of
/// Crank–Nicolson reads), velocity and pressure.
#[test]
fn restart_continues_bitwise() {
    for scheme in ["bdf2", "crank-nicolson"] {
        let text = box_of_two(ALL, WAVE, 0.05, &TIME.replace("bdf2", scheme));
        let (_, whole) = to_step(&text, &format!("rs_{scheme}_w"), 12, None);
        let (dir, _) = to_step(&text, &format!("rs_{scheme}_a"), 6, None);
        let file = dir.join("restart.h5");
        let (_, two) = to_step(&text, &format!("rs_{scheme}_b"), 12, Some(&file));
        assert!(whole.les_k.is_some());
        assert_eq!(whole.les_k, two.les_k, "{scheme}: k");
        assert_eq!(whole.vof, two.vof, "{scheme}: the volume-of-fluid state");
        assert_eq!(whole.state.p, two.state.p, "{scheme}: p");
        assert_eq!(whole.state.u.x, two.state.u.x, "{scheme}: u_x");
    }
}

/// A rejected step leaves k, α and the subgrid fluxes as before it: an
/// adaptive run ends where its steps say, within its own bounds.
#[test]
fn an_adaptive_run_keeps_the_volume() {
    let time = "[time]\nscheme = \"bdf2\"\ntime_step = 2e-2\nsteps = 1\nadaptive = true\n\
                max_cfl = 0.3\nerror_tolerance = 1e-3\n";
    let text = box_of_two(ALL, WAVE, 0.05, time);
    let (dir, r) = to_step(&text, "adaptive", 15, None);
    let (_, vof) = rows(&dir, "vof.csv");
    let (a, b) = (&vof[0], vof.last().unwrap());
    assert!((b[2] - a[2] + b[4] - a[4]).abs() < 1e-10);
    assert!(r.les_k.unwrap()[0].iter().all(|k| *k > 0.0));
}

/// The part of the subgrid dissipation at the interface is a column of the
/// ledger, at most the whole; the result names the subgrid terms that the
/// case leaves out, and none that it models.
#[test]
fn the_ledger_and_the_limitations_tell_the_interface() {
    let text = box_of_two(ALL, WAVE, 0.05, TIME);
    let (dir, _) = to_step(&text, "ledger", 3, None);
    let (head, l) = rows(&dir, "balance.csv");
    let at = |n: &str| head.iter().position(|h| h == n).expect(n);
    let (all, part) = (
        at("subgrid_dissipation"),
        at("subgrid_dissipation_interface"),
    );
    for r in &l {
        assert!(
            r[part] > 0.0 && r[part] < r[all],
            "{} of {}",
            r[part],
            r[all]
        );
    }
    let named = |les: &str| {
        let c = FlowCase::from_toml(&box_of_two(les, WAVE, 0.05, TIME), &std::env::temp_dir());
        foehncraft_flow::limitations::before_run(&c.unwrap())
            .into_iter()
            .find(|l| l.code.to_string() == "LIM012")
            .unwrap()
            .message
    };
    assert!(named("[les]\n").contains("subgrid surface tension"));
    assert!(named("[les]\n").contains("subgrid flux of the volume fraction"));
    assert!(!named(ALL).contains("surface tension"));
}

/// A gauge gives the height of the water of a tank at rest, also inside a
/// cell and with the wire in a plane of faces, and refuses a tilted gravity.
#[test]
fn a_gauge_gives_the_height_of_the_water() {
    let tank = |g: &str| {
        let walls: String = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
            .iter()
            .map(|b| format!("[boundary.{b}]\ntype = \"wall\"\n"))
            .collect();
        format!(
            r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [1.0, 1.0, 1.0]
cells = [8, 8, 8]
[fluid]
density = 1.2
viscosity = 1.8e-5
[gravity]
vector = {g}
[les]
model = "k-equation"
[vof]
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1e-3
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[[vof.region]]
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [2.0, 2.0, 0.4375]
[[vof.gauge]]
name = "middle"
point = [0.5, 0.3, 0.0]
{walls}
[solver]
algorithm = "piso"
[time]
time_step = 1e-3
steps = 1
[output]
fields_every = 0
[verification]
require_convergence = false
"#
        )
    };
    let (dir, _) = to_step(&tank("[0.0, 0.0, -9.81]"), "gauge", 3, None);
    let (head, l) = rows(&dir, "vof.csv");
    assert_eq!(head.last().unwrap(), "middle_height");
    let h = *l.last().unwrap().last().unwrap();
    assert!((h - 0.4375).abs() < 1e-6, "height {h}");
    let e = FlowCase::from_toml(&tank("[1.0, 0.0, -9.81]"), &std::env::temp_dir())
        .and_then(|c| c.validate())
        .unwrap_err();
    assert!(format!("{e:#}").contains("vof.gauge"), "{e:#}");
}

/// What `[les]` with two fluids refuses, and the wrong settings.
#[test]
fn refusals() {
    let ok = |les: &str, more: &str| {
        let time = format!("{TIME}{more}");
        FlowCase::from_toml(&box_of_two(les, WAVE, 0.05, &time), &std::env::temp_dir())
            .and_then(|c| foehncraft_flow::les::validate(&c))
    };
    ok("[les]\n", "").unwrap();
    ok(ALL, "").unwrap();
    let refused = [
        ("[les]\n[les.dynamic]\n", "[les.dynamic]"),
        ("[les]\n[les.wall_model]\n", "[les.wall_model]"),
        ("[les]\n[les.k_equation]\n", "k-equation"),
        (
            "[les]\nmodel = \"k-equation\"\n[les.k_equation]\ninitial = -1.0\n",
            ">= 0",
        ),
        (
            "[les]\n[les.interface]\ndamping_side = \"light\"\n",
            "damping = 1.0",
        ),
        (
            "[les]\n[les.interface]\ndamping = 1.0\ndamping_side = \"oil\"\n",
            "oil",
        ),
        ("[les]\n[les.interface]\nflux_constant = 1.0\n", "needs"),
        (
            "[les]\n[les.interface]\ncentral_blending = 0.5\n",
            "central",
        ),
    ];
    for (les, word) in refused {
        let e = ok(les, "").unwrap_err();
        assert_eq!(diag::of_error(&e).code.to_string(), "LES001", "{les}");
        assert!(format!("{e:#}").contains(word), "{les}: {e:#}");
    }
    // the interface terms without two fluids
    let text = box_of_two("[les]\n[les.interface]\ndamping = 1.0\n", WAVE, 0.05, TIME);
    let (i, j) = (text.find("[vof]").unwrap(), text.find("[initial]").unwrap());
    let one = format!("{}{}", &text[..i], &text[j..]);
    let c = FlowCase::from_toml(&one, &std::env::temp_dir());
    assert!(
        c.and_then(|c| foehncraft_flow::les::validate(&c)).is_err(),
        "[les.interface] without [vof]"
    );
}

/// Three ranks write the files of one rank byte for byte: the residuals,
/// the integrals of the interface, the fields with k and the damping, the
/// restart file with the subgrid fluxes.
#[test]
fn ranks_write_the_files_of_one_rank() {
    use foehncraft_flow::engine::{self, RunOptions};
    let text = box_of_two(ALL, WAVE, 0.05, &TIME.replace("steps = 1", "steps = 4"));
    let run = |ranks: usize| {
        let mut case = FlowCase::from_toml(&text, &std::env::temp_dir()).unwrap();
        case.run.rank_count = ranks;
        case.run.threads = Some(ranks);
        let dir = out(&format!("ranks_{ranks}"));
        engine::run(&case, "ranks", &dir, &RunOptions::default(), |_| {}).unwrap();
        dir
    };
    let (one, three) = (run(1), run(3));
    let files = [
        "history.csv",
        "balance.csv",
        "vof.csv",
        "les_interface.csv",
        "fields.vtkhdf",
        "restart.h5",
    ];
    for f in files {
        let (a, b) = (std::fs::read(one.join(f)), std::fs::read(three.join(f)));
        let a = a.unwrap_or_else(|e| panic!("{f}: {e}"));
        assert!(a == b.unwrap(), "{f} on 3 ranks differs from one rank");
    }
}
