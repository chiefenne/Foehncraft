//! Two fluids by the volume-of-fluid method (L3, stage MP1): the advection
//! of α by THINC, CICSAM and upwind on the device kernels of the run
//! (Zalesak's slotted disk, one revolution; conservation to round-off),
//! the refusals of the first version.

use foehncraft_flow::case::{FlowCase, run};
use foehncraft_flow::diag;
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn out(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("foehncraft_vof_{name}_{}", std::process::id()))
}

/// Zalesak's slotted disk (Zalesak 1979): radius 15, slot 5 wide and 25
/// long, in [0, 100]² on `n` × `n` cells, turned about (50, 50) once in
/// T = 628.
fn zalesak(scheme: &str, n: usize, kind: &str) -> FlowCase {
    let text = format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "{kind}"
dimension = 2
upper = [100.0, 100.0, 1.0]
cells = [{n}, {n}, 1]
[fluid]
density = 1.0
viscosity = 1.0
[vof]
scheme = "{scheme}"
[[vof.phase]]
name = "a"
density = 1.0
viscosity = 1.0
[[vof.phase]]
name = "b"
density = 1.0
viscosity = 1.0
[[vof.region]]
shape = "cylinder"
centre = [50.0, 75.0, 0.5]
radius = 15.0
[[vof.region]]
shape = "box"
lower = [47.5, 60.0, -1.0]
upper = [52.5, 85.0, 2.0]
alpha = 0.0
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[time]
time_step = 1.0
steps = 1
"#
    );
    FlowCase::from_toml(&text, &cases()).unwrap()
}

/// The relative L1 error Σ|α − α₀| V / Σ α₀ V after one revolution, the
/// relative change of the phase volume and α's range.
fn revolve(scheme: &str, n: usize, kind: &str) -> (f64, f64, [f64; 2]) {
    let case = zalesak(scheme, n, kind);
    let w = std::f64::consts::PI / 314.0;
    let u = move |x: [f64; 3], _t: f64| [w * (50.0 - x[1]), w * (x[0] - 50.0), 0.0];
    // one revolution in 1256 steps of 0.5 (sub-steps keep Co ≤ 0.25)
    let r = foehncraft_flow::vof::advect(&case, &u, 0.5, 1256, None).unwrap();
    let v = &r.volume;
    let e: f64 = (0..v.len())
        .map(|c| (r.end[c] - r.start[c]).abs() * v[c])
        .sum();
    let v0: f64 = (0..v.len()).map(|c| r.start[c] * v[c]).sum();
    let t = &r.totals;
    // conservation: the change of the volume is the clipped part and what
    // crossed the boundary (the rotation has a normal velocity on the box
    // sides; α there is all but zero)
    let dv = (t.volume - t.volume_start + t.clipped_volume + t.volume_out) / t.volume_start;
    assert!(dv.abs() < 1e-12, "{scheme}: volume not conserved: {dv:e}");
    (
        e / v0,
        (t.volume - t.volume_start) / t.volume_start,
        t.alpha_range,
    )
}

#[test]
fn zalesak_disk_thinc_cicsam_upwind() {
    let mut errs = Vec::new();
    for s in ["thinc", "cicsam", "upwind"] {
        let (e, dv, range) = revolve(s, 100, "hex");
        eprintln!("zalesak {s}: L1 {e:.4}, volume change {dv:.2e}, alpha {range:?}");
        assert!(range[0] >= 0.0 && range[1] <= 1.0);
        errs.push(e);
    }
    // the sharpening schemes beat upwind by far; THINC is the sharpest
    assert!(errs[0] < errs[1] && errs[1] < errs[2], "{errs:?}");
    assert!(errs[0] < 0.06, "THINC L1 error {}", errs[0]);
}

#[test]
fn zalesak_disk_thinc_on_polygons() {
    let (e, _, range) = revolve("thinc", 100, "poly");
    eprintln!("zalesak thinc poly: L1 {e:.4}, alpha {range:?}");
    assert!(e < 0.11, "THINC L1 error on polygons {e}");
}

/// The code a case text is refused with.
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
    let base = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [1.0, 1.0, 0.1]
cells = [4, 4, 1]
[fluid]
density = 1.0
viscosity = 1.0
[vof]
[[vof.phase]]
name = "a"
density = 1000.0
viscosity = 1e-3
[[vof.phase]]
name = "b"
density = 1.0
viscosity = 1e-5
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
"#;
    // steady
    assert_eq!(refused(base), "VOF002");
    let tr = format!("{base}[time]\ntime_step = 0.01\nsteps = 1\n");
    // a turbulence model with an elliptic equation, a hybrid model
    for t in [
        "model = \"k-epsilon-zeta-f\"\n",
        "model = \"k-omega-sst\"\n[turbulence.hybrid]\nmodel = \"ddes\"\n",
    ] {
        assert_eq!(refused(&format!("{tr}[turbulence]\n{t}")), "VOF002");
    }
    assert_eq!(
        refused(&tr.replace("[vof]\n", "[vof]\ninterface_damping = -1.0\n")),
        "VOF001"
    );
    // one phase only
    let one = tr.replacen(
        "[[vof.phase]]\nname = \"b\"\ndensity = 1.0\nviscosity = 1e-5\n",
        "",
        1,
    );
    assert_eq!(refused(&one), "VOF001");
    // a bad Courant number
    assert_eq!(
        refused(&tr.replace("[vof]\n", "[vof]\nmax_courant = 2.0\n")),
        "VOF001"
    );
    // a contact angle: out of range, on no wall, without surface tension
    for (more, sigma) in [
        ("ymin = 190.0", 0.07),
        ("inlet = 60.0", 0.07),
        ("ymin = 60.0", 0.0),
    ] {
        let vof = format!("[vof]\nsurface_tension = {sigma}\ncontact_angle = {{ {more} }}\n");
        assert_eq!(refused(&tr.replace("[vof]\n", &vof)), "VOF001", "{more}");
    }
    // an inflow on a boundary the case does not have
    assert_eq!(
        refused(&tr.replace(
            "[boundary.xmin]",
            "[vof.inflow]\ninlet = 1.0\n[boundary.xmin]"
        )),
        "VOF001"
    );
}

/// The computer-graphics benchmark of the disk (owner rule: interface
/// topics benchmark graphics algorithms too): a semi-Lagrangian level set
/// (Staniforth & Côté 1991; Enright, Fedkiw et al. 2002 use it in graphics)
/// with Catmull-Rom interpolation and the exact back-trace of the rotation,
/// no reinitialisation. φ is the signed distance of the slotted disk made
/// by CSG; α of a cell is clamp(½ − φ/h); the error is measured as for VOF.
fn level_set_disk(n: usize) -> f64 {
    let h = 100.0 / n as f64;
    let x = |i: usize| (i as f64 + 0.5) * h;
    let sd = |px: f64, py: f64| {
        let disk = ((px - 50.0).powi(2) + (py - 75.0).powi(2)).sqrt() - 15.0;
        // the slot as a box: negative inside
        let dx = (px - 50.0).abs() - 2.5;
        let dy = (py - 72.5).abs() - 12.5;
        let slot = dx.max(dy).min(0.0) + (dx.max(0.0).powi(2) + dy.max(0.0).powi(2)).sqrt();
        disk.max(-slot)
    };
    let mut phi: Vec<f64> = (0..n * n).map(|c| sd(x(c % n), x(c / n))).collect();
    let alpha =
        |p: &[f64]| -> Vec<f64> { p.iter().map(|v| (0.5 - v / h).clamp(0.0, 1.0)).collect() };
    let a0 = alpha(&phi);
    let cr = |p: [f64; 4], t: f64| {
        let v = 0.5
            * (2.0 * p[1]
                + (p[2] - p[0]) * t
                + (2.0 * p[0] - 5.0 * p[1] + 4.0 * p[2] - p[3]) * t * t
                + (3.0 * (p[1] - p[2]) + p[3] - p[0]) * t * t * t);
        // clamp to the neighbours (no new extrema)
        v.clamp(p[1].min(p[2]), p[1].max(p[2]))
    };
    let w = std::f64::consts::PI / 314.0;
    let (dt, steps) = (0.5, 1256);
    let (s, c) = ((w * dt).sin(), (w * dt).cos());
    for _ in 0..steps {
        let old = phi.clone();
        let at = |i: isize, j: isize| {
            let i = i.clamp(0, n as isize - 1) as usize;
            let j = j.clamp(0, n as isize - 1) as usize;
            old[i + n * j]
        };
        for (k, p) in phi.iter_mut().enumerate() {
            // back-trace: turn the point back by ω dt about (50, 50)
            let (rx, ry) = (x(k % n) - 50.0, x(k / n) - 50.0);
            let (bx, by) = (50.0 + c * rx + s * ry, 50.0 - s * rx + c * ry);
            let (fx, fy) = (bx / h - 0.5, by / h - 0.5);
            let (i0, j0) = (fx.floor() as isize, fy.floor() as isize);
            let (tx, ty) = (fx - i0 as f64, fy - j0 as f64);
            let row = |j: isize| cr([at(i0 - 1, j), at(i0, j), at(i0 + 1, j), at(i0 + 2, j)], tx);
            *p = cr([row(j0 - 1), row(j0), row(j0 + 1), row(j0 + 2)], ty);
        }
    }
    let a = alpha(&phi);
    let e: f64 = a.iter().zip(&a0).map(|(p, q)| (p - q).abs()).sum();
    e / a0.iter().sum::<f64>()
}

#[test]
fn zalesak_disk_level_set_benchmark() {
    let e = level_set_disk(100);
    eprintln!("zalesak semi-Lagrangian level set: L1 {e:.4}");
    // the graphics reference: kept as a number to compare with, not a bar
    // THINC has to pass
    assert!(e.is_finite() && e < 0.5, "level set L1 error {e}");
}

/// Martin & Moyce (1952), Phil. Trans. R. Soc. A 244, 312-324, part IV,
/// table 2 (n² = 2, a = 2¼ in): the surge front Z = z/a at T = n t √(g/a)
/// (docs/verification/DATA_SOURCES.md section 3h).
const MARTIN_MOYCE: [(f64, f64); 12] = [
    (1.19, 1.44),
    (1.56, 1.89),
    (1.87, 2.33),
    (2.26, 2.78),
    (2.57, 3.22),
    (2.88, 3.67),
    (3.25, 4.11),
    (3.59, 4.56),
    (3.89, 5.00),
    (4.20, 5.44),
    (4.54, 5.89),
    (4.85, 6.33),
];

/// The collapse of a water column in air (density ratio 828) on h = a/8:
/// the surge front against the measurements, the water volume conserved.
#[test]
fn dam_break_martin_moyce() {
    let text = std::fs::read_to_string(cases().join("vof_dam_break.toml")).unwrap();
    let text = text
        .replace("cells = [168, 45, 1]", "cells = [84, 22, 1]")
        .replace("time_step = 2.5e-4", "time_step = 5e-4")
        .replace("steps = 1200", "steps = 560")
        .replace("fields_every = 100", "fields_every = 0");
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out("dam");
    run(&case, "dam", &dir, |_| {}).unwrap();
    let csv = std::fs::read_to_string(dir.join("vof.csv")).unwrap();
    let mut lines = csv.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (ct, cx, cv, cc) = (col("time"), col("x_max"), col("volume"), col("clipped"));
    let rows: Vec<Vec<f64>> = lines
        .map(|l| {
            l.split(',')
                .map(|v| v.parse::<f64>().unwrap_or(f64::NAN))
                .collect()
        })
        .collect();
    let a: f64 = 0.05715;
    let h = 0.6 / 84.0;
    let tz: Vec<(f64, f64)> = rows
        .iter()
        .map(|r| (r[ct] * (2.0 * 9.81 / a).sqrt(), (r[cx] + 0.5 * h) / a))
        .collect();
    let mut worst: f64 = 0.0;
    for (t, z) in MARTIN_MOYCE {
        let k = tz.iter().position(|p| p.0 >= t).unwrap();
        let (p, q) = (tz[k - 1], tz[k]);
        let zs = p.1 + (q.1 - p.1) * (t - p.0) / (q.0 - p.0);
        let d = (zs - z) / z;
        eprintln!(
            "dam break: T {t:.2}: Z measured {z:.2}, computed {zs:.2} ({:+.1} %)",
            100.0 * d
        );
        worst = worst.max(d.abs());
    }
    // the front runs ahead of the measurements by 5 to 17 % on h = a/16
    // (the gate of the experiment took time to lift); a/8 alike
    assert!(
        worst < 0.2,
        "surge front off the measurements by {worst:.3}"
    );
    let (first, last) = (&rows[0], rows.last().unwrap());
    let dv = (last[cv] - first[cv] + last[cc]) / first[cv];
    assert!(dv.abs() < 1e-9, "water volume not conserved: {dv:e}");
}

/// The static drop: the Laplace jump σ/R within 15 %, the spurious
/// currents below 0.3 m/s (balanced CSF, density ratio 828).
#[cfg(feature = "hdf5")]
#[test]
fn static_drop_laplace_jump() {
    let case = FlowCase::from_toml(
        &std::fs::read_to_string(cases().join("vof_static_drop.toml")).unwrap(),
        &cases(),
    )
    .unwrap();
    let dir = out("drop");
    run(&case, "drop", &dir, |_| {}).unwrap();
    let f = foehncraft_mesh::vtkhdf::hdf5_file()
        .open(dir.join("fields.vtkhdf"))
        .unwrap();
    let g = f.group("VTKHDF/internal").unwrap();
    let read = |n: &str| {
        g.dataset(&format!("CellData/{n}"))
            .unwrap()
            .read_raw::<f64>()
            .unwrap()
    };
    let (a, p, s) = (read("volume_fraction"), read("pressure"), read("speed"));
    let mean = |pick: &dyn Fn(f64) -> bool| {
        let v: Vec<f64> = (0..a.len()).filter(|&c| pick(a[c])).map(|c| p[c]).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let dp = mean(&|x| x > 0.99) - mean(&|x| x < 0.01);
    let umax = s.iter().copied().fold(0.0, f64::max);
    eprintln!("static drop: dp {dp:.2} Pa (exact 35), spurious {umax:.3} m/s");
    assert!((dp - 35.0).abs() < 0.15 * 35.0, "Laplace jump {dp}");
    assert!(umax < 0.3, "spurious currents {umax}");
}

/// Water mist at the right wall of a box with an open top rises, stops and
/// falls back, and air follows it through the top. When the flow turns, the
/// density at the top face changes from that of the mist to that of air in
/// one step; the velocity below it must not jump with it (it did, by the
/// ratio of the two, up to 800).
#[test]
fn air_that_follows_water_through_an_open_top_makes_no_jump() {
    let text = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.04, 0.04, 0.01]
cells = [10, 10, 1]
[fluid]
density = 1.2
viscosity = 1.8e-5
[gravity]
vector = [0.0, -9.81, 0.0]
[initial]
velocity = ["-0.3 * sin(pi * x / 0.04) * cos(pi * y / 0.08)", "-0.6 * cos(pi * x / 0.04) * sin(pi * y / 0.08)", 0.0]
[vof]
[[vof.phase]]
name = "water"
density = 998.2
viscosity = 1.0e-3
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[[vof.region]]
shape = "box"
lower = [0.028, -1.0, -1.0]
upper = [1.0, 1.0, 1.0]
alpha = 0.2
[boundary]
xmin = { type = "wall" }
xmax = { type = "wall" }
ymin = { type = "wall" }
ymax = { type = "static-pressure-outlet", pressure = 101325.0 }
zmin = { type = "symmetry" }
zmax = { type = "symmetry" }
[solver]
algorithm = "piso"
[time]
scheme = "bdf1"
time_step = 5e-4
steps = 200
[verification]
require_convergence = false
"#;
    let c = FlowCase::from_toml(text, &cases()).unwrap();
    let dir = out("open_top");
    run(&c, "open_top", &dir, |_| {}).unwrap();
    let csv = std::fs::read_to_string(dir.join("balance.csv")).unwrap();
    let mut lines = csv.lines().filter(|l| !l.starts_with('#'));
    let k = lines
        .next()
        .unwrap()
        .split(',')
        .position(|h| h == "kinetic_energy")
        .unwrap();
    let e: Vec<f64> = lines
        .map(|l| l.split(',').nth(k).unwrap().parse().unwrap())
        .collect();
    let jump = e.windows(2).map(|w| w[1] / w[0]).fold(0.0, f64::max);
    eprintln!("open top: the kinetic energy grows by {jump:.3} in a step at most");
    assert!(jump < 1.2, "the kinetic energy jumps by {jump}");
}

/// The columns of `vof.csv` by name, one row per step.
fn vof_rows(dir: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let csv = std::fs::read_to_string(dir.join("vof.csv")).unwrap();
    let mut lines = csv.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<String> = lines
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

/// Runs a phase-change example with `edits` and returns the time and the
/// liquid volume per step, and the last row by column name.
fn phase_run(
    file: &str,
    name: &str,
    edits: &[(&str, &str)],
) -> (Vec<(f64, f64)>, std::collections::BTreeMap<String, f64>) {
    let mut text = std::fs::read_to_string(cases().join(file)).unwrap();
    for (a, b) in edits {
        assert!(text.contains(a), "{file}: no `{a}`");
        text = text.replace(a, b);
    }
    let case = FlowCase::from_toml(&text, &cases()).unwrap();
    let dir = out(name);
    let rep = run(&case, name, &dir, |_| {}).unwrap();
    // the volume account of the run (net boundary volume flow against the
    // volume made) is one of its checks
    assert!(rep.failures.is_empty(), "{name}: {:?}", rep.failures);
    let (head, rows) = vof_rows(&dir);
    let col = |n: &str| head.iter().position(|h| h == n).unwrap();
    let (ct, cv) = (col("time"), col("volume"));
    let series = rows.iter().map(|r| (r[ct], r[cv])).collect();
    let last = rows.last().unwrap();
    let named = head.iter().cloned().zip(last.iter().copied()).collect();
    (series, named)
}

/// The worst relative deviation of a computed length from the exact one
/// over the rows after the first `skip`.
fn worst(
    series: &[(f64, f64)],
    skip: usize,
    len: impl Fn(f64) -> f64,
    exact: impl Fn(f64) -> f64,
) -> f64 {
    series
        .iter()
        .skip(skip)
        .map(|&(t, v)| (len(v) / exact(t) - 1.0).abs())
        .fold(0.0, f64::max)
}

/// The Stefan problem (MP2): the vapour layer on a wall 10 K above T_sat
/// grows as δ = 2λ√(α_v t) (water at 1 atm); the liquid volume closes
/// with the outflow and the evaporated mass.
#[test]
fn phase_change_stefan() {
    stefan("stefan", "");
}

/// The Stefan problem on a mesh whose inner nodes swing by up to four cells:
/// the interface, the energy and the phase change do not see the motion.
#[test]
fn phase_change_stefan_on_a_moving_mesh() {
    stefan(
        "stefan_moving",
        "[mesh_motion]\ndisplacement = [\"2e-5 * sin(pi * x / 1e-3) * \
         sin(2 * pi * (t - 0.02753) / 0.1)\", 0.0, 0.0]\n",
    );
}

fn stefan(name: &str, more: &str) {
    let time = format!("{more}[time]");
    let (s, last) = phase_run(
        "vof_stefan.toml",
        name,
        &[
            ("steps = 661", "steps = 300"),
            ("fields_every = 100", "fields_every = 0"),
            ("[time]", &time),
        ],
    );
    let (l, a) = (1.0e-3, 4.0e-10);
    let (lam, av) = (0.067_741_985_626_831_74, 1.978_878_679_494_709e-5);
    let w = worst(&s, 20, |v| l - v / a, |t| 2.0 * lam * (av * t).sqrt());
    eprintln!("{name}: worst deviation of δ {:.2} %", 100.0 * w);
    assert!(w < 0.02, "vapour layer off the exact δ by {w:.4}");
    // V₀ = V + V_out + m/ρ_l, V_out = m (1/ρ_v − 1/ρ_l) (the continuity
    // takes the volume the phase change makes)
    let (rl, rv) = (958.372729, 0.597623116);
    let (v0, m) = (9.0e-4 * a, last["evaporated"]);
    let liquid = (last["volume"] + last["volume_out"] + m / rl - v0) / v0;
    let made = last["volume_out"] / (m * (1.0 / rv - 1.0 / rl)) - 1.0;
    eprintln!("{name}: liquid account {liquid:e}, volume made {made:e}");
    assert!(liquid.abs() < 1e-6, "liquid volume account {liquid:e}");
    assert!(
        made.abs() < 1e-9,
        "outflow against the volume made {made:e}"
    );
}

/// The sucking problem (MP2): the vapour layer grows into a liquid 2 K
/// superheated, δ = 2β√(α_l t); the liquid carries its thermal layer.
#[test]
fn phase_change_sucking() {
    let (s, _) = phase_run(
        "vof_sucking.toml",
        "sucking",
        &[
            ("steps = 800", "steps = 400"),
            ("fields_every = 200", "fields_every = 0"),
        ],
    );
    let (l, a) = (1.2e-3, 9.0e-12);
    let (beta, al) = (3.389_359_871_358_738_7, 1.675_804_574_892_131_6e-7);
    let w = worst(&s, 0, |v| l - v / a, |t| 2.0 * beta * (al * t).sqrt());
    eprintln!("sucking: worst deviation of δ {:.2} %", 100.0 * w);
    assert!(w < 0.025, "vapour layer off the exact δ by {w:.4}");
}

/// Scriven's bubble (MP2) on a thin sector of the sphere: R = 2β√(α_l t)
/// in water 1.25 K superheated, from 0.1 mm to 0.2 mm.
#[test]
fn phase_change_scriven() {
    let (s, _) = phase_run(
        "vof_scriven.toml",
        "scriven",
        &[
            ("steps = 1447", "steps = 540"),
            ("fields_every = 250", "fields_every = 0"),
        ],
    );
    // the sector (examples/meshes/sphere_sector.py): a square pyramid of
    // half angle 2°, solid angle 4 tan²θ/n³, n = √(1 + 2 tan²θ)
    let t2 = 2.0f64.to_radians().tan();
    let om = 4.0 * t2 * t2 / (1.0 + 2.0 * t2 * t2).powf(1.5);
    let (r0, r1) = (2.0e-6f64, 5.0e-4f64);
    let total = om * (r1.powi(3) - r0.powi(3)) / 3.0;
    let radius = |v: f64| (3.0 * (total - v + om * r0.powi(3) / 3.0) / om).cbrt();
    let (beta, al) = (4.066_930_541_557_649_5, 1.675_804_574_892_131_6e-7);
    let w = worst(&s, 0, radius, |t| 2.0 * beta * (al * t).sqrt());
    eprintln!("scriven: worst deviation of R {:.2} %", 100.0 * w);
    assert!(w < 0.04, "bubble radius off the exact R by {w:.4}");
}

/// A drop of water in air under gravity and surface tension in a box of
/// 8 mm, 32 × 32 cells; `sides` are the boundary tables of x.
#[cfg(feature = "hdf5")]
fn small_drop(centre: [f64; 2], sides: &str, more: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.008, 0.008, 0.00025]
cells = [32, 32, 1]
[fluid]
density = 1.205
viscosity = 1.82e-5
[vof]
surface_tension = 0.07
[[vof.phase]]
name = "water"
density = 998.2
viscosity = 1.0e-3
[[vof.phase]]
name = "air"
density = 1.205
viscosity = 1.82e-5
[[vof.region]]
shape = "cylinder"
centre = [{}, {}, 0.0]
radius = 0.002
{sides}
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
algorithm = "piso"
[solver.pressure]
tolerance = 1e-12
[output]
fields_every = 0
[verification]
require_convergence = false
{more}
"#,
        centre[0], centre[1]
    )
}

#[cfg(feature = "hdf5")]
const WALLS: &str = r#"
[boundary.xmin]
type = "wall"
[boundary.xmax]
type = "wall"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
"#;

/// The run `text` to step `steps` (from `restart`), and its restart file.
#[cfg(feature = "hdf5")]
fn to_step(
    text: &str,
    name: &str,
    steps: usize,
    restart: Option<&Path>,
) -> (PathBuf, foehncraft_flow::restart::Restart) {
    let mut c = FlowCase::from_toml(text, &cases()).unwrap();
    c.time.as_mut().unwrap().steps = Some(steps);
    c.run.restart = restart.map(Path::to_path_buf);
    let dir = out(name);
    run(&c, name, &dir, |_| {}).unwrap();
    let file = dir.join("restart.h5");
    let r = foehncraft_flow::restart::read(&file).unwrap();
    (file, r)
}

/// A run stopped at half of its steps and continued from its restart file
/// is the run without the stop, bit for bit: α, the density levels, the
/// totals, the phase change, velocity, pressure and fluxes.
#[cfg(feature = "hdf5")]
#[test]
fn restart_continues_bitwise() {
    let gravity = "[gravity]\nvector = [0.0, -9.81, 0.0]\n";
    let time =
        |s: &str| format!("{gravity}[time]\nscheme = \"{s}\"\ntime_step = 1e-4\nsteps = 1\n");
    let stefan = std::fs::read_to_string(cases().join("vof_stefan.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace("fields_every = 100", "fields_every = 0");
    let runs = [
        ("bdf1", small_drop([0.004, 0.004], WALLS, &time("bdf1"))),
        ("bdf2", small_drop([0.004, 0.004], WALLS, &time("bdf2"))),
        ("stefan", stefan),
    ];
    for (name, text) in &runs {
        let (_, whole) = to_step(text, &format!("rs_{name}_w"), 40, None);
        let (file, _) = to_step(text, &format!("rs_{name}_a"), 20, None);
        let (_, two) = to_step(text, &format!("rs_{name}_b"), 40, Some(&file));
        assert!(whole.vof.is_some());
        assert_eq!(whole.vof, two.vof, "{name}: the volume-of-fluid state");
        assert_eq!(whole.state.p, two.state.p, "{name}: p");
        assert_eq!(whole.state.u.x, two.state.u.x, "{name}: u_x");
        assert_eq!(whole.state.u.y, two.state.u.y, "{name}: u_y");
        assert_eq!(whole.state.mass_flux, two.state.mass_flux, "{name}: fluxes");
    }
}

/// VOF004: a file of a run without `[vof]`, and one with other phases.
#[cfg(feature = "hdf5")]
#[test]
fn restart_that_does_not_fit_is_refused() {
    let time = "[time]\ntime_step = 1e-5\nsteps = 1\n";
    let text = small_drop([0.004, 0.004], WALLS, time);
    let (file, _) = to_step(&text, "misfit_a", 1, None);
    let i = text.find("[vof]").unwrap();
    let j = text.find("\n[boundary.xmin]").unwrap();
    let (plain, _) = to_step(
        &format!("{}{}", &text[..i], &text[j..]),
        "misfit_b",
        1,
        None,
    );
    let other = text.replace("name = \"water\"", "name = \"oil\"");
    for (t, f) in [(&text, &plain), (&other, &file)] {
        let mut c = FlowCase::from_toml(t, &cases()).unwrap();
        c.time.as_mut().unwrap().steps = Some(2);
        c.run.restart = Some(f.clone());
        let e = run(&c, "misfit", &out("misfit"), |_| {}).unwrap_err();
        assert_eq!(diag::of_error(&e).code.to_string(), "VOF004");
    }
}

#[cfg(feature = "hdf5")]
const PERIODIC: &str = r#"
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
"#;

/// Two fluids of the density ratio 828 that move with one velocity keep it
/// to round-off in every time scheme: the mass that the time term asks for
/// is the mass that the fluxes bring (second-order backward differences and
/// Crank–Nicolson lost up to several per cent of the velocity where the
/// interface passed).
#[cfg(feature = "hdf5")]
#[test]
fn a_uniform_stream_of_two_fluids_stays_uniform() {
    for scheme in ["bdf1", "bdf2", "crank-nicolson"] {
        let more = format!(
            "[initial]\nvelocity = [0.7, 0.4, 0.0]\n\
             [time]\nscheme = \"{scheme}\"\ntime_step = 1e-4\nsteps = 1\n"
        );
        let text = small_drop([0.004, 0.004], PERIODIC, &more)
            .replace("surface_tension = 0.07", "surface_tension = 0.0");
        let (_, r) = to_step(&text, &format!("uniform_{scheme}"), 40, None);
        let off = |u: &[f64], v: f64| u.iter().fold(0.0f64, |m, u| m.max((u - v).abs()));
        let e = off(&r.state.u.x, 0.7).max(off(&r.state.u.y, 0.4));
        eprintln!("uniform stream, {scheme}: off by {e:.1e} m/s");
        assert!(e < 1e-9, "{scheme}: the velocity is off by {e:e}");
    }
}

/// A drop that lies across the corner of a doubly periodic box and moves
/// through both pairs is the drop in the middle of the box, shifted: the
/// advection, the curvature, the surface tension and the balanced pressure
/// force see the period. The volume is conserved.
#[cfg(feature = "hdf5")]
#[test]
fn periodic_drop_is_shift_invariant() {
    let more = "[initial]\nvelocity = [1.0, 0.5, 0.0]\n[time]\ntime_step = 2e-5\nsteps = 1\n";
    let (n, steps) = (32usize, 100);
    let mid = small_drop([0.004, 0.004], PERIODIC, more);
    // half a box off in x and in y: four pieces in the corners
    let mut corner = small_drop([0.0, 0.0], PERIODIC, more);
    for c in [[0.008, 0.0], [0.0, 0.008], [0.008, 0.008]] {
        let r = format!(
            "[[vof.region]]\nshape = \"cylinder\"\ncentre = [{}, {}, 0.0]\nradius = 0.002\n",
            c[0], c[1]
        );
        corner = corner.replacen("\n[boundary.xmin]", &format!("\n{r}[boundary.xmin]"), 1);
    }
    let (_, a) = to_step(&mid, "per_mid", steps, None);
    let (_, b) = to_step(&corner, "per_corner", steps, None);
    let by_id = |r: &foehncraft_flow::restart::Restart, v: &[f64]| {
        let mut o = vec![0.0; n * n];
        for (c, &g) in r.cell_id.iter().enumerate() {
            o[g as usize] = v[c];
        }
        o
    };
    let alpha = |r: &foehncraft_flow::restart::Restart| {
        let v = &r.vof.as_ref().unwrap().cells;
        by_id(r, &v.iter().find(|(k, _)| k == "alpha").unwrap().1)
    };
    let (aa, ab) = (alpha(&a), alpha(&b));
    let (ua, ub) = (by_id(&a, &a.state.u.x), by_id(&b, &b.state.u.x));
    let (mut da, mut du): (f64, f64) = (0.0, 0.0);
    for j in 0..n {
        for i in 0..n {
            let c = i + n * j;
            let s = (i + n / 2) % n + n * ((j + n / 2) % n);
            da = da.max((aa[c] - ab[s]).abs());
            du = du.max((ua[c] - ub[s]).abs());
        }
    }
    // it moved: 2 mm in x
    let moved = aa
        .iter()
        .enumerate()
        .map(|(c, x)| x * ((c % n) as f64 + 0.5))
        .sum::<f64>()
        / aa.iter().sum::<f64>()
        - n as f64 / 2.0;
    eprintln!(
        "periodic drop: alpha differs by {da:.1e}, u by {du:.1e} m/s; moved {moved:.2} cells"
    );
    assert!(da < 1e-6 && du < 1e-6, "alpha {da:.3e}, u {du:.3e}");
    for d in ["per_mid", "per_corner"] {
        let (head, rows) = vof_rows(&out(d));
        let v = head.iter().position(|h| h == "volume").unwrap();
        let k = head.iter().position(|h| h == "clipped").unwrap();
        let (f, l) = (&rows[0], rows.last().unwrap());
        let e = (l[v] - f[v] + l[k] - f[k]) / f[v];
        eprintln!("{d}: volume account {e:.1e}, clipped {:.1e}", l[k] / f[v]);
        assert!(e.abs() < 1e-12, "{d}: volume account {e:e}");
    }
}

/// Two layers in a periodic channel driven by a pressure gradient (water
/// below, a light oil above, both h/2 thick): the exact piecewise
/// parabola with one shear stress at the interface. The error is that of the
/// face viscosity at the interface, of first order in the cell size.
#[cfg(feature = "hdf5")]
#[test]
fn periodic_two_layer_poiseuille() {
    let e: Vec<f64> = [16, 32, 64].into_iter().map(two_layers).collect();
    assert!(e[2] < 0.015, "profile off by {:.4}", e[2]);
    // (the ratios are 1.68 and 1.75, towards 2)
    assert!(e[0] / e[2] > 2.5, "no convergence: {e:?}");
}

/// The largest error of the two layers over the largest velocity, with `n`
/// cells across the channel.
#[cfg(feature = "hdf5")]
fn two_layers(n: usize) -> f64 {
    let (h, g) = (0.01, 2.0);
    let (m1, m2) = (0.1, 0.02);
    let text = format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [0.0005, {h}, 0.001]
cells = [4, {n}, 1]
[fluid]
density = 800.0
viscosity = {m2}
[vof]
[[vof.phase]]
name = "heavy"
density = 1000.0
viscosity = {m1}
[[vof.phase]]
name = "light"
density = 800.0
viscosity = {m2}
[[vof.region]]
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [1.0, {}, 1.0]
[boundary.xmin]
type = "periodic"
partner = "xmax"
pressure_gradient = {g}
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
algorithm = "piso"
# (ν Δt/Δx² = 32 with a jump of μ: the transposed stress is explicit
# within an outer iteration)
outer_iterations = 3
[solver.pressure]
tolerance = 1e-12
[time]
scheme = "bdf1"
time_step = 0.005
steps = 800
[output]
fields_every = 0
[verification]
require_convergence = false
"#,
        h / 2.0
    );
    let (_, r) = to_step(&text, &format!("layers{n}"), 800, None);
    // μ u'' = −G per layer, u = 0 on the walls, u and μ u' continuous at h/2
    let a = h / 2.0;
    let tau = g * a * (m1 - m2) / (2.0 * (m1 + m2)); // μ u' at the interface
    let exact = |y: f64| {
        let (m, d, s) = if y < a {
            (m1, y, 1.0)
        } else {
            (m2, h - y, -1.0)
        };
        // d from the wall: μ du/dd = s τ + G (a − d)
        (s * tau * d + g * (a * d - 0.5 * d * d)) / m
    };
    let (mut e, mut top): (f64, f64) = (0.0, 0.0);
    for (c, &id) in r.cell_id.iter().enumerate() {
        let y = ((id as usize / 4) as f64 + 0.5) * h / n as f64;
        e = e.max((r.state.u.x[c] - exact(y)).abs());
        top = top.max(exact(y));
    }
    eprintln!(
        "two layers: largest error {:.2} % of u_max {top:.4} m/s",
        100.0 * e / top
    );
    e / top
}

/// A mass flow through a periodic pair is refused (VOF002).
#[test]
fn periodic_mass_flow_is_refused() {
    let text = std::fs::read_to_string(cases().join("vof_static_drop.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace(
            "[boundary.xmin]\ntype = \"wall\"\n[boundary.xmax]\ntype = \"wall\"",
            "[boundary.xmin]\ntype = \"periodic\"\npartner = \"xmax\"\nmass_flow = 0.1\n\
             [boundary.xmax]\ntype = \"periodic\"",
        );
    assert!(text.contains("mass_flow"));
    assert_eq!(refused(&text), "VOF002");
}

/// The root n (1/s) of Chandrasekhar's eq. X(113) without surface tension
/// for g = 1 m/s², the wave number `k`, one kinematic viscosity `nu` and the
/// density shares `a` = ρ/(ρ₁ + ρ₂) of the lower and the upper layer.
#[cfg(feature = "hdf5")]
fn growth_rate(k: f64, nu: f64, a: [f64; 2]) -> f64 {
    let f = |n: f64| {
        let q = (k * k + n / nu).sqrt();
        let d = (a[0] - a[1]) * nu;
        -(k / (n * n) * (a[0] - a[1]) + 1.0) * (q - k) - 4.0 * k * a[0] * a[1]
            + 4.0 * k * k / n * d * ((a[1] - a[0]) * q + k * (a[0] - a[1]))
            + 4.0 * k.powi(3) / (n * n) * d * d * (q - k).powi(2)
    };
    let inviscid = (k * (a[1] - a[0])).sqrt();
    let (mut lo, mut hi) = (0.5 * inviscid, inviscid);
    assert!(f(lo) > 0.0 && f(hi) < 0.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if f(m) > 0.0 { lo = m } else { hi = m }
    }
    lo
}

/// The Rayleigh–Taylor instability of one wave across a periodic pair
/// (density ratio 3, equal kinematic viscosity ν): the amplitude grows from
/// rest as a₀ cosh(n t) with the growth rate n of the dispersion relation of
/// two deep viscous layers (Chandrasekhar 1961, Hydrodynamic and
/// Hydromagnetic Stability, section 94, eq. 113; inviscid: √(A g k) =
/// 1.772 1/s, here 1.689 1/s) and the depth factor √tanh(k H/2).
#[cfg(feature = "hdf5")]
#[test]
fn rayleigh_taylor_growth_rate() {
    let text = std::fs::read_to_string(cases().join("vof_rayleigh_taylor.toml"))
        .unwrap()
        .replace("\r\n", "\n");
    let i = text.find("fraction = ").unwrap();
    let j = i + text[i..].find('\n').unwrap();
    let (a0, n) = (0.005, 64usize);
    let text = format!(
        "{}fraction = \"min(1, max(0, 0.5 + {n} * (y - 0.5 - {a0}*cos(6.283185307*x))))\"{}",
        &text[..i],
        &text[j..]
    )
    .replace("upper = [2.0, 1.0, 0.01]", "upper = [1.0, 1.0, 0.01]")
    .replace("cells = [256, 128, 1]", &format!("cells = [{n}, {n}, 1]"))
    .replace("fields_every = 100", "fields_every = 0");
    let k = 2.0 * std::f64::consts::PI;
    let amplitude = |r: &foehncraft_flow::restart::Restart| {
        let a = &r.vof.as_ref().unwrap().cells;
        let a = &a.iter().find(|(k, _)| k == "alpha").unwrap().1;
        let h = 1.0 / n as f64;
        // the height of the interface is 1 − ∫α dy
        r.cell_id
            .iter()
            .zip(a)
            .map(|(&id, a)| -2.0 * a * (k * ((id as usize % n) as f64 + 0.5) * h).cos() * h * h)
            .sum::<f64>()
    };
    let rate = growth_rate(k, 5e-4, [0.25, 0.75]) * (0.5 * k).tanh().sqrt();
    let (_, r1) = to_step(&text, "rt_1", 240, None);
    let (_, r2) = to_step(&text, "rt_2", 480, None);
    let (a1, a2) = (amplitude(&r1), amplitude(&r2));
    let exact = |t: f64| a0 * (rate * t).cosh();
    eprintln!(
        "Rayleigh-Taylor: a(0.6 s) {a1:.5} exact {:.5}, a(1.2 s) {a2:.5} exact {:.5}",
        exact(0.6),
        exact(1.2)
    );
    let e = a2 / exact(1.2) - 1.0;
    assert!(e.abs() < 0.03, "the amplitude is off by {:.2} %", 100.0 * e);
}

/// A tank or a column of water under air, `n` cells, `motion` its
/// `[mesh_motion]` and gravity, water up to the height `depth`.
#[cfg(feature = "hdf5")]
fn water_box(upper: [f64; 2], n: [usize; 2], depth: f64, sides: [&str; 4], more: &str) -> String {
    let [x0, x1, y0, y1] = sides;
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [{}, {}, 0.01]
cells = [{}, {}, 1]
[fluid]
density = 1.2
viscosity = 1.8e-5
[vof]
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1.0e-3
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[[vof.region]]
shape = "box"
lower = [-9.0, -9.0, -9.0]
upper = [9.0, {depth}, 9.0]
[boundary]
xmin = {x0}
xmax = {x1}
ymin = {y0}
ymax = {y1}
zmin = {{ type = "symmetry" }}
zmax = {{ type = "symmetry" }}
[solver]
algorithm = "piso"
[solver.pressure]
tolerance = 1e-11
[output]
fields_every = 0
[verification]
require_convergence = false
{more}
"#,
        upper[0], upper[1], n[0], n[1]
    )
}

#[cfg(feature = "hdf5")]
fn cell_field(r: &foehncraft_flow::restart::Restart, v: &[f64]) -> Vec<f64> {
    let mut o = vec![0.0; r.cell_id.len()];
    for (c, &g) in r.cell_id.iter().enumerate() {
        o[g as usize] = v[c];
    }
    o
}

#[cfg(feature = "hdf5")]
fn alpha_field(r: &foehncraft_flow::restart::Restart) -> Vec<f64> {
    let v = &r.vof.as_ref().unwrap().cells;
    cell_field(r, &v.iter().find(|(k, _)| k == "alpha").unwrap().1)
}

/// The account of `vof.csv` of the run `name`: (the change of the volume
/// not explained by the clipped part, the clipped part), relative.
#[cfg(feature = "hdf5")]
fn volume_account(name: &str) -> (f64, f64) {
    let (head, rows) = vof_rows(&out(name));
    let at = |h: &str| head.iter().position(|x| x == h).unwrap();
    let (v, k) = (at("volume"), at("clipped"));
    let (f, l) = (&rows[0], rows.last().unwrap());
    (
        (l[v] - f[v] + l[k] - f[k]) / f[v],
        rows.iter().map(|r| r[k].abs()).fold(0.0, f64::max) / f[v],
    )
}

/// A piston lifts a column of water under air without gravity, with the
/// constant acceleration a: the volume of the water stays to round-off on
/// the squeezed mesh, both fluids move with the piston, and the pressure on
/// the piston is a (ρ_w h_w + ρ_a h_a).
#[cfg(feature = "hdf5")]
#[test]
fn piston_lifts_a_water_column() {
    const SYM: &str = "{ type = \"symmetry\" }";
    let (a, dt, steps) = (3.0, 1e-3, 200usize);
    // (BDF2 takes the density of two old levels while the interface crosses a
    // cell: on a fixed mesh a slug of water is off by the same 3 to 6 %, and
    // the error falls with the step)
    for (scheme, band) in [("bdf1", 0.01), ("bdf2", 0.04)] {
        let more = format!(
            "[mesh_motion]\ndisplacement = [0.0, \"(1 - y / 0.4) * {a} / 2 * t^2\", 0.0]\n\
             [time]\nscheme = \"{scheme}\"\ntime_step = {dt}\nsteps = 1\n"
        );
        let text = water_box(
            [0.04, 0.4],
            [4, 40],
            0.2,
            [
                SYM,
                SYM,
                "{ type = \"wall\" }",
                "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
            ],
            &more,
        );
        // (the time-consistent flux of the default lets the velocity of the
        // cells at the interface lag behind the fluxes by up to 8 %, on a
        // fixed mesh too)
        let text = text.replace(
            "algorithm = \"piso\"",
            "algorithm = \"piso\"\nrhie_chow = \"transient\"",
        );
        let name = format!("piston_{scheme}");
        let (_, r) = to_step(&text, &name, steps, None);
        let t = dt * steps as f64;
        let lift = 0.5 * a * t * t;
        let (al, p, v) = (
            alpha_field(&r),
            cell_field(&r, &r.state.p),
            cell_field(&r, &r.state.u.y),
        );
        // the cells of the squeezed mesh are (0.4 − lift)/40 high
        let h = (0.4 - lift) / 40.0;
        let water = al.iter().sum::<f64>() * h / 4.0;
        // from the centre of the lowest to that of the highest cell
        let exact = a * (1000.0 * (0.2 - 0.5 * h) + 1.2 * (0.2 - lift - 0.5 * h));
        let ew = water / 0.2 - 1.0;
        let ep = (p[0] - p[4 * 39]) / exact - 1.0;
        let ev = v
            .iter()
            .map(|v| (v - a * t).abs() / (a * t))
            .fold(0.0, f64::max);
        let (e, clip) = volume_account(&name);
        eprintln!(
            "piston {scheme}: water {ew:.1e}, p off by {ep:.2e}, v by {ev:.2e}; volume account {e:.1e}, \
             clipped {clip:.1e}"
        );
        assert!(
            e.abs() < 1e-12 && clip < 1e-9,
            "volume {e:e}, clipped {clip:e}"
        );
        assert!(ew.abs() < 1e-9, "water in the cells off by {ew:e}");
        assert!(ep.abs() < band, "pressure on the piston off by {ep}");
        assert!(ev < band, "velocity off by {ev}");
    }
}

/// A tank that speeds up along x is the tank at rest with gravity tilted
/// against the acceleration: the water piles up at the rear wall in the
/// same way, seen from the tank.
#[cfg(feature = "hdf5")]
#[test]
fn accelerated_tank_is_the_tank_under_tilted_gravity() {
    const WALL: &str = "{ type = \"wall\" }";
    let (a, dt, steps) = (3.0, 1e-3, 250usize);
    let time = format!("[time]\nscheme = \"bdf1\"\ntime_step = {dt}\nsteps = 1\n");
    let tank = |more: &str| {
        water_box(
            [0.4, 0.3],
            [40, 30],
            0.12,
            [WALL; 4],
            &format!("{more}{time}"),
        )
    };
    // t (t + Δt) a/2: the velocity of the walls in step n is a n Δt, that of
    // the tilted gravity with backward Euler
    let moving = tank(&format!(
        "[gravity]\nvector = [0.0, -9.81, 0.0]\n\
         [mesh_motion]\ndisplacement = [\"{a} / 2 * t * (t + {dt})\", 0.0, 0.0]\n"
    ));
    let tilted = tank(&format!("[gravity]\nvector = [-{a}, -9.81, 0.0]\n"));
    let (_, m) = to_step(&moving, "tank_moving", steps, None);
    let (_, r) = to_step(&tilted, "tank_tilted", steps, None);
    let (am, ar) = (alpha_field(&m), alpha_field(&r));
    let (um, ur) = (cell_field(&m, &m.state.u.x), cell_field(&r, &r.state.u.x));
    let n = am.len() as f64;
    let speed = a * dt * steps as f64;
    let da = am.iter().zip(&ar).map(|(x, y)| (x - y).abs()).sum::<f64>() / n;
    let water = |x: &[f64], u: &[f64], s: f64| {
        x.iter().zip(u).map(|(a, u)| a * (u - s)).sum::<f64>() / x.iter().sum::<f64>()
    };
    let (wm, wr) = (water(&am, &um, speed), water(&ar, &ur, 0.0));
    let moved = ar.iter().enumerate().map(|(c, x)| {
        let start = if c / 40 < 12 { 1.0 } else { 0.0 };
        (x - start).abs()
    });
    let moved = moved.sum::<f64>() / n;
    let (e, clip) = volume_account("tank_moving");
    eprintln!(
        "tank: alpha differs by {da:.2e} (moved {moved:.2e}), mean u of the water {wm:.4} \
         against {wr:.4} m/s; volume account {e:.1e}, clipped {clip:.1e}"
    );
    assert!(e.abs() < 1e-12, "volume account {e:e}");
    assert!(
        da < 0.05 * moved,
        "alpha differs by {da}, the water moved {moved}"
    );
    assert!(
        (wm - wr).abs() < 0.03 * wr.abs().max(0.02),
        "{wm} against {wr}"
    );
}

/// A run on a deforming mesh stopped and continued is the run without the
/// stop, bit for bit.
#[cfg(feature = "hdf5")]
#[test]
fn moving_mesh_restart_continues_bitwise() {
    for scheme in ["bdf1", "bdf2"] {
        let more = format!(
            "[gravity]\nvector = [0.0, -9.81, 0.0]\n[mesh_motion]\n\
             displacement = [\"0.02 * sin(12 * t)\", 0.0, 0.0]\n\
             [time]\nscheme = \"{scheme}\"\ntime_step = 2e-3\nsteps = 1\n"
        );
        let text = water_box(
            [0.4, 0.3],
            [20, 15],
            0.12,
            ["{ type = \"wall\" }"; 4],
            &more,
        );
        let (_, whole) = to_step(&text, &format!("mrs_{scheme}_w"), 40, None);
        let (file, _) = to_step(&text, &format!("mrs_{scheme}_a"), 20, None);
        let (_, two) = to_step(&text, &format!("mrs_{scheme}_b"), 40, Some(&file));
        assert_eq!(whole.vof, two.vof, "{scheme}: the volume-of-fluid state");
        assert_eq!(whole.state.p, two.state.p, "{scheme}: p");
        assert_eq!(whole.state.u.x, two.state.u.x, "{scheme}: u_x");
        assert_eq!(
            whole.state.mass_flux, two.state.mass_flux,
            "{scheme}: fluxes"
        );
    }
}

/// A plane channel of the height 2 and ν = 1/395 between its walls, driven
/// by the pressure gradient 1, with the k-ω SST or a k-ε model; `vof`: its
/// two fluids.
#[cfg(feature = "hdf5")]
fn turbulent_channel(model: &str, vof: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 2
upper = [20.0, 2.0, 0.1]
cells = [2, 64, 1]
grading = {{ y = {{ ratio = 60.0, symmetric = true }} }}
[fluid]
density = 1.0
viscosity = 0.002531645569620253
{vof}
[turbulence]
model = "{model}"
[initial]
velocity = [17.0, 0.0, 0.0]
turbulence_intensity = 0.05
viscosity_ratio = 30.0
[boundary.xmin]
type = "periodic"
partner = "xmax"
pressure_gradient = 1.0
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
algorithm = "piso"
outer_iterations = 3
[time]
scheme = "bdf1"
time_step = 0.05
steps = 1
[output]
fields_every = 0
[verification]
require_convergence = false
"#
    )
}

/// The `[vof]` tables of water (ρ₁, μ₁) below `y` under the fluid of the
/// channel, with the damping factor `b`.
#[cfg(feature = "hdf5")]
fn layer(rho: f64, mu: f64, y: f64, b: f64) -> String {
    format!(
        r#"[vof]
interface_damping = {b}
[[vof.phase]]
name = "liquid"
density = {rho}
viscosity = {mu}
[[vof.phase]]
name = "gas"
density = 1.0
viscosity = 0.002531645569620253
[[vof.region]]
shape = "box"
lower = [-1.0, -1.0, -1.0]
upper = [30.0, {y}, 1.0]
"#
    )
}

/// Two fluids with the same properties are one fluid: the turbulent channel
/// flow with an interface in its middle is the one without `[vof]`.
#[cfg(feature = "hdf5")]
#[test]
fn turbulent_channel_of_two_equal_fluids_is_that_of_one() {
    for model in ["k-omega-sst", "k-epsilon", "realizable-k-epsilon"] {
        let vof = layer(1.0, 0.002531645569620253, 1.0, 0.0);
        let (_, one) = to_step(&turbulent_channel(model, ""), "eq_1", 40, None);
        let (_, two) = to_step(&turbulent_channel(model, &vof), "eq_2", 40, None);
        let e = one
            .state
            .u
            .x
            .iter()
            .zip(&two.state.u.x)
            .map(|(a, b)| (a - b).abs() / 17.0)
            .fold(0.0, f64::max);
        eprintln!("{model}: u off by {e:.1e}");
        assert!(e < 1e-9, "{model}: u off by {e:e}");
    }
}

/// A lid that drags liquid over cells with slanted faces (non-orthogonality
/// far above 70°): two fluids with the same properties take the pressure
/// force of one fluid, face for face, and flow as it does (to 1e-4 of the
/// lid speed: the Rhie–Chow term weighs the two cells of a face by D). With
/// the slope taken across the face, Δp/(d·n̂), the speed grew without end.
#[cfg(feature = "hdf5")]
#[test]
fn two_equal_fluids_flow_as_one_over_slanted_faces() {
    let cavity = |mesh: &str, vof: &str| {
        format!(
            r#"
case_format = "0.7"
[mesh.generate]
{mesh}
dimension = 2
upper = [1.0, 1.0, 0.02]
[fluid]
density = 1000.0
viscosity = 1.0
{vof}
[boundary]
xmin = {{ type = "wall" }}
xmax = {{ type = "wall" }}
ymin = {{ type = "wall" }}
ymax = {{ type = "wall", velocity = [1.0, 0.0, 0.0] }}
zmin = {{ type = "symmetry" }}
zmax = {{ type = "symmetry" }}
[solver]
algorithm = "piso"
[time]
scheme = "bdf1"
time_step = 1e-3
steps = 1
[verification]
require_convergence = false
"#
        )
    };
    let phase = |name: &str| {
        format!("[[vof.phase]]\nname = \"{name}\"\ndensity = 1000.0\nviscosity = 1.0\n")
    };
    let vof = format!(
        "[vof]\n{}{}[[vof.region]]\nshape = \"box\"\nlower = [-1.0, -1.0, -1.0]\nupper = [2.0, 0.5, 1.0]\n",
        phase("lower"),
        phase("upper")
    );
    for (name, mesh) in [
        ("tet", "type = \"tet\"\ncells = [100, 6, 1]"),
        (
            "poly",
            "type = \"poly\"\ncells = [60, 13, 1]\nperturb = 0.3",
        ),
    ] {
        let one = cavity(mesh, "");
        let two = cavity(mesh, &vof);
        let (_, one) = to_step(&one, &format!("slant_{name}_1"), 20, None);
        let (_, two) = to_step(&two, &format!("slant_{name}_2"), 20, None);
        let mut e = 0.0_f64;
        for (a, b) in [
            (&one.state.u.x, &two.state.u.x),
            (&one.state.u.y, &two.state.u.y),
        ] {
            e = a
                .iter()
                .zip(b)
                .map(|(a, b)| (a - b).abs())
                .fold(e, f64::max);
        }
        eprintln!("{name}: u off by {e:.1e} of the lid speed");
        assert!(e < 5e-4, "{name}: u off by {e:e}");
    }
}

/// Water at rest under air in flat cells with slanted faces (non-orthogonality
/// far above 70°). The spurious flow at the uneven interface stays bounded;
/// with the slope taken across the face, Δp/(d·n̂), it grew until the
/// run stopped at step 16.
#[cfg(feature = "hdf5")]
#[test]
fn water_under_air_stays_calm_over_slanted_faces() {
    let text = r#"
case_format = "0.7"
[mesh.generate]
type = "poly"
cells = [60, 13, 1]
perturb = 0.3
dimension = 2
upper = [1.0, 1.3, 0.02]
[fluid]
density = 1.2
viscosity = 1.8e-5
[gravity]
vector = [0.0, -9.81, 0.0]
reference_point = [0.0, 1.3, 0.0]
[vof]
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1.0e-3
[[vof.phase]]
name = "air"
density = 1.2
viscosity = 1.8e-5
[[vof.region]]
shape = "box"
lower = [-9.0, -9.0, -9.0]
upper = [9.0, 0.65, 9.0]
[boundary]
xmin = { type = "wall" }
xmax = { type = "wall" }
ymin = { type = "wall" }
ymax = { type = "static-pressure-outlet", pressure = 101325.0 }
zmin = { type = "symmetry" }
zmax = { type = "symmetry" }
[solver]
algorithm = "piso"
[time]
scheme = "bdf1"
time_step = 1e-3
steps = 1
[verification]
require_convergence = false
"#;
    let (_, r) = to_step(text, "calm", 20, None);
    let u = r
        .state
        .u
        .x
        .iter()
        .chain(&r.state.u.y)
        .fold(0.0_f64, |a, x| a.max(x.abs()));
    eprintln!("largest velocity {u:.2} m/s");
    assert!(u < 1.5, "the fluids move with {u:.1e} m/s");
}

/// The turbulence damping of Egorov et al. (2004): a gas flows over a thin,
/// nearly rigid liquid layer. The interface acts on it like the wall below,
/// so the bulk velocity is that of the channel of one fluid; without the
/// damping the turbulence passes the interface and brakes the gas.
#[cfg(feature = "hdf5")]
#[test]
fn interface_damping_makes_the_interface_a_wall_for_the_gas() {
    // the velocity in the middle of the channel
    let centre = |vof: &str, name: &str| {
        let (_, r) = to_step(&turbulent_channel("k-omega-sst", vof), name, 1200, None);
        cell_field(&r, &r.state.u.x)[2 * 32]
    };
    let one = centre("", "damp_1");
    let with = centre(&layer(1000.0, 2.5, 0.01, 10.0), "damp_10");
    let without = centre(&layer(1000.0, 2.5, 0.01, 0.0), "damp_0");
    eprintln!("centre velocity: one fluid {one:.3}, damped {with:.3}, not damped {without:.3}");
    assert!((with / one - 1.0).abs() < 0.02, "damped {with}, wall {one}");
    assert!(without / one < 0.95, "not damped {without}, wall {one}");
}

/// Water that runs over a step under air with a turbulence model.
#[cfg(feature = "hdf5")]
fn turbulent_sloshing(model: &str, scheme: &str) -> String {
    let more = format!(
        "[turbulence]\nmodel = \"{model}\"\n[initial]\nturbulence_intensity = 0.05\n\
         velocity = [0.5, 0.0, 0.0]\n[gravity]\nvector = [3.0, -9.81, 0.0]\n\
         [time]\nscheme = \"{scheme}\"\ntime_step = 1e-3\nsteps = 1\n"
    );
    const WALL: &str = "{ type = \"wall\" }";
    water_box(
        [0.4, 0.4],
        [24, 24],
        0.2,
        [
            WALL,
            WALL,
            WALL,
            "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
        ],
        &more,
    )
}

/// A turbulent run stopped and continued is the run without the stop, bit
/// for bit, k and ω (ε) too.
#[cfg(feature = "hdf5")]
#[test]
fn turbulent_restart_continues_bitwise() {
    for (model, scheme) in [("k-omega-sst", "bdf1"), ("k-epsilon", "bdf2")] {
        let text = turbulent_sloshing(model, scheme);
        let (_, whole) = to_step(&text, &format!("tr_{model}_w"), 40, None);
        let (file, _) = to_step(&text, &format!("tr_{model}_a"), 20, None);
        let (_, two) = to_step(&text, &format!("tr_{model}_b"), 40, Some(&file));
        assert_eq!(whole.vof, two.vof, "{model}: the volume-of-fluid state");
        assert_eq!(whole.state.p, two.state.p, "{model}: p");
        assert_eq!(whole.state.u.x, two.state.u.x, "{model}: u_x");
        let (a, b) = (
            whole.state.turbulence.as_ref().unwrap(),
            two.state.turbulence.as_ref().unwrap(),
        );
        assert_eq!(format!("{a:?}"), format!("{b:?}"), "{model}: turbulence");
    }
}

/// A drop on a wall without gravity: a half disc relaxes to the arc of a
/// circle that meets the wall under the contact angle θ. Its area gives the
/// radius, A = R² (θ − sin θ cos θ), the height R (1 − cos θ) and the half
/// width of the base R sin θ. Returns how far the height and the base are
/// off (relative).
#[cfg(feature = "hdf5")]
fn sessile(angle: f64, n: usize) -> [f64; 2] {
    let r0 = 0.002;
    // (0.08 s: six times the viscous time R²/ν; the step below the limit of
    // the capillary waves)
    let steps = (2000.0 * (n as f64 / 32.0).powf(1.5)) as usize;
    let more = format!(
        "[time]\nscheme = \"bdf1\"\ntime_step = {}\nsteps = 1\n",
        0.08 / steps as f64
    );
    let text = water_box(
        [0.005, 0.005],
        [n, n],
        0.0,
        [
            "{ type = \"symmetry\" }",
            "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
            "{ type = \"wall\" }",
            "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
        ],
        &more,
    )
    .replace(
        "shape = \"box\"\nlower = [-9.0, -9.0, -9.0]\nupper = [9.0, 0, 9.0]",
        &format!("shape = \"cylinder\"\ncentre = [0.0, 0.0, 0.0]\nradius = {r0}"),
    )
    .replace(
        "[vof]\n",
        &format!("[vof]\nsurface_tension = 0.07\ncontact_angle = {{ ymin = {angle} }}\n"),
    )
    .replace("viscosity = 1.0e-3", "viscosity = 0.3")
    .replace("viscosity = 1.8e-5", "viscosity = 1e-3");
    let name = format!("sessile_{angle}_{n}");
    let (_, r) = to_step(&text, &name, steps, None);
    let a = alpha_field(&r);
    let h = 0.005 / n as f64;
    let area = a.iter().sum::<f64>() * h * h;
    // the water in the first column and in the lowest row
    let height = (0..n).map(|j| a[j * n]).sum::<f64>() * h;
    let base = a[..n].iter().sum::<f64>() * h;
    let t = angle.to_radians();
    let radius = (2.0 * area / (t - t.sin() * t.cos())).sqrt();
    // (the row and the column hold the mean over the width of a cell)
    let exact = [
        radius * (1.0 - t.cos()),
        radius * t.sin() - 0.5 * h / t.tan(),
    ];
    eprintln!(
        "{name}: height {height:.3e} ({:+.1} %), base {base:.3e} ({:+.1} %)",
        100.0 * (height / exact[0] - 1.0),
        100.0 * (base / exact[1] - 1.0)
    );
    [height / exact[0] - 1.0, base / exact[1] - 1.0]
}

#[cfg(feature = "hdf5")]
#[test]
fn sessile_drop_meets_the_wall_under_the_contact_angle() {
    // (at 45 degrees the viscous drop still spreads at the end)
    for angle in [60.0, 90.0, 120.0, 135.0] {
        let [height, base] = sessile(angle, 32);
        assert!(height.abs() < 0.03, "{angle}: height off by {height}");
        assert!(base.abs() < 0.03, "{angle}: base off by {base}");
    }
}

/// A falling drop on the axis of a wedge gets no swirl: the two side planes
/// have the viscosity of their cell whatever the sign of the round-off flux
/// through them (it was 3e-5 m/s after three steps and 1e-3 m/s after five).
#[cfg(feature = "hdf5")]
#[test]
fn a_drop_in_a_wedge_gets_no_swirl() {
    let text = std::fs::read_to_string(cases().join("vof_drop_spread.toml"))
        .unwrap()
        .replace("\r\n", "\n")
        .replace("fields_every = 50", "fields_every = 0");
    let (_, r) = to_step(&text, "wedge_drop", 8, None);
    let fastest = |u: &[f64]| u.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    assert!(fastest(&r.state.u.x) > 0.4, "the drop falls");
    let swirl = fastest(&r.state.u.z);
    assert!(swirl < 1e-10, "swirl of {swirl} m/s");
}

/// The tables of a body cut out of the mesh.
#[cfg(feature = "hdf5")]
fn cut_body(shape: &str) -> String {
    format!(
        "[immersed]\nmethod = \"cut\"\n[[immersed.body]]\nname = \"body\"\n{shape}\n\
         [boundary.body]\ntype = \"wall\"\n"
    )
}

/// The force of the fluid on the boundary `name` of a finished run (N).
#[cfg(feature = "hdf5")]
fn force_on(run: &str, name: &str) -> [f64; 3] {
    let text = std::fs::read_to_string(out(run).join("flow.json")).unwrap();
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    let all = v["solves"][0]["boundaries"].as_array().unwrap();
    let b = all.iter().find(|b| b["name"] == name).unwrap();
    [0, 1, 2].map(|k| b["force"][k].as_f64().unwrap())
}

/// Archimedes: water at rest pushes a cylinder that is cut out of the mesh
/// upwards with the weight of the water it takes the place of, and stays at
/// rest although no cell line follows the cylinder.
#[cfg(feature = "hdf5")]
#[test]
fn cut_cylinder_under_water_feels_the_weight_of_the_displaced_water() {
    let more = format!(
        "{}[gravity]\nvector = [0.0, -9.81, 0.0]\n[time]\nscheme = \"bdf1\"\n\
         time_step = 1e-3\nsteps = 1\n",
        cut_body("shape = \"cylinder\"\ncentre = [0.21, 0.15, 0.0]\nradius = 0.05")
    );
    const WALL: &str = "{ type = \"wall\" }";
    let text = water_box(
        [0.4, 0.4],
        [40, 40],
        0.3,
        [
            WALL,
            WALL,
            WALL,
            "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
        ],
        &more,
    );
    let (_, r) = to_step(&text, "archimedes", 50, None);
    let f = force_on("archimedes", "body");
    let exact = 1000.0 * 9.81 * std::f64::consts::PI * 0.05_f64.powi(2) * 0.01;
    let u = r
        .state
        .u
        .x
        .iter()
        .chain(&r.state.u.y)
        .fold(0.0_f64, |a, x| a.max(x.abs()));
    eprintln!("force {f:?}, exact {exact}, largest velocity {u:.1e}");
    assert!(
        (f[1] / exact - 1.0).abs() < 0.01,
        "buoyancy {f:?}, exact {exact}"
    );
    assert!(f[0].abs() < 1e-3 * exact, "side force {f:?}");
    // (the air over the water feels that the start pressure settles)
    assert!(u < 5e-3, "the fluids move with {u:.1e} m/s");
}

/// A water column runs against a block: cut out of the mesh along its cell
/// lines, and left out by the mesh generator. Both are the same flow.
#[cfg(feature = "hdf5")]
#[test]
fn cut_block_is_the_block_of_the_mesh() {
    let time = "[gravity]\nvector = [0.0, -9.81, 0.0]\n[time]\nscheme = \"bdf1\"\n\
                time_step = 1e-3\nsteps = 1\n";
    const WALL: &str = "{ type = \"wall\" }";
    let sides = [
        WALL,
        WALL,
        WALL,
        "{ type = \"static-pressure-outlet\", pressure = 101325.0 }",
    ];
    let block = "lower = [0.24, 0.0, 0.0]\nupper = [0.28, 0.06, 0.01]";
    let cut = format!(
        "{}{time}",
        cut_body(&format!(
            "shape = \"box\"\n{}",
            block.replace("0.0, 0.0]", "-0.1, -0.1]")
        ))
    );
    let meshed = format!("[boundary.body]\ntype = \"wall\"\n{time}");
    let base = |more: &str| {
        water_box([0.4, 0.4], [40, 40], 0.2, sides, more)
            .replace("upper = [9.0, 0.2, 9.0]", "upper = [0.1, 0.2, 9.0]")
    };
    let a = to_step(&base(&cut), "block_cut", 250, None).1;
    let text = base(&meshed).replace(
        "[fluid]",
        &format!("[[mesh.generate.remove]]\nname = \"body\"\n{block}\n[fluid]"),
    );
    let b = to_step(&text, "block_mesh", 250, None).1;
    eprintln!("cells {} {}", a.cell_id.len(), b.cell_id.len());
    let (x, y) = (alpha_field(&a), alpha_field(&b));
    let d: f64 = x.iter().zip(&y).map(|(a, b)| (a - b).abs()).sum();
    let s: f64 = y.iter().sum();
    let (f, g) = (
        force_on("block_cut", "body"),
        force_on("block_mesh", "body"),
    );
    eprintln!("alpha differs by {:.2e}, force {f:?} {g:?}", d / s);
    assert_eq!(x.len(), y.len());
    assert!(d / s < 0.04, "the water differs by {:.2e}", d / s);
    assert!((f[0] / g[0] - 1.0).abs() < 0.03, "force {f:?} and {g:?}");
}

/// The passive scalar `name` of a restart file and the mass per cell.
#[cfg(feature = "hdf5")]
fn scalar_field(r: &foehncraft_flow::restart::Restart, i: usize) -> Vec<f64> {
    cell_field(r, &r.state.scalars[i].phi)
}

/// Water that sloshes with a dye and with a scalar that is 1 everywhere.
/// The 1 stays 1, the mass of the dye stays, and with no diffusivity in the
/// air the dye stays in the water.
#[cfg(feature = "hdf5")]
#[test]
fn scalars_go_with_the_two_fluids() {
    const WALL: &str = "{ type = \"wall\" }";
    let more = "[gravity]\nvector = [3.0, -9.81, 0.0]\n\
                [scalars.one]\ndiffusivity = 1e-5\ninitial = 1.0\n\
                [scalars.dye]\ndiffusivity = 1e-6\ninitial = \"if(y < 0.2, if(x < 0.2, 1, 0), 0)\"\n\
                [vof.scalar_diffusivity]\ndye = [1e-6, 0.0]\n\
                [time]\nscheme = \"bdf1\"\ntime_step = 1e-3\nsteps = 1\n";
    let text = water_box([0.4, 0.4], [40, 40], 0.2, [WALL; 4], more);
    for steps in [1, 300] {
        let (_, r) = to_step(&text, "scalars", steps, None);
        let a = alpha_field(&r);
        let names = ["dye", "one"];
        for (i, name) in names.iter().enumerate() {
            let c = scalar_field(&r, i);
            let mass = |k: usize| 1000.0 * a[k] + 1.2 * (1.0 - a[k]);
            let total: f64 = (0..c.len()).map(|k| mass(k) * c[k]).sum();
            let air: f64 = (0..c.len())
                .filter(|&k| a[k] < 1e-3)
                .map(|k| c[k].abs())
                .fold(0.0, f64::max);
            let lo = c.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = c.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            eprintln!("{steps} {name}: total {total:.12e}, range {lo:e} {hi:e}, in air {air:.2e}");
            let exact = if i == 0 { 4.0e5 } else { 8.0096e5 };
            let (near, range) = if i == 0 { (1e-7, 0.02) } else { (1e-12, 1e-12) };
            assert!(
                (total / exact - 1.0).abs() < near,
                "{name}: total {total:e}"
            );
            assert!(
                lo > i as f64 - range && hi < 1.0 + range,
                "{name}: {lo} to {hi}"
            );
        }
    }
}

/// A dye diffuses in a layer of water at rest under air: none enters the
/// air, and the profile in the water is the series of the closed layer.
#[cfg(feature = "hdf5")]
#[test]
fn dye_diffuses_in_the_water_alone() {
    const SYM: &str = "{ type = \"symmetry\" }";
    const WALL: &str = "{ type = \"wall\" }";
    let more = "[scalars.dye]\ndiffusivity = 1e-3\ninitial = \"if(y < 0.2, 1 + cos(pi * y / 0.2), 0)\"\n\
                [vof.scalar_diffusivity]\ndye = [1e-3, 0.0]\n\
                [time]\nscheme = \"bdf1\"\ntime_step = 0.02\nsteps = 1\n";
    let text = water_box([0.04, 0.4], [4, 80], 0.2, [SYM, SYM, WALL, WALL], more);
    let steps = 200;
    let (_, r) = to_step(&text, "dye", steps, None);
    let c = scalar_field(&r, 0);
    let t = 0.02 * steps as f64;
    let q = std::f64::consts::PI / 0.2;
    let decay = (-1e-3 * q * q * t).exp();
    let (mut worst, mut air) = (0.0_f64, 0.0_f64);
    for j in 0..80 {
        let y = (j as f64 + 0.5) * 0.005;
        if y < 0.2 {
            worst = worst.max((c[4 * j] - 1.0 - decay * (q * y).cos()).abs());
        } else {
            air = air.max(c[4 * j].abs());
        }
    }
    eprintln!("dye: decay {decay:.3}, off by {worst:.2e}, in the air {air:.1e}");
    assert!(worst < 3e-3, "dye is off by {worst}");
    assert!(air < 1e-12, "dye in the air: {air:e}");
}

/// A dye passes from the wall below through water and air to the wall above
/// on cells ten times as high in the air as in the water: the steady profile
/// is a straight line in each layer, and the face between them takes each
/// half cell with its own length.
#[cfg(feature = "hdf5")]
#[test]
fn dye_passes_two_layers_of_unequal_cells() {
    const SYM: &str = "{ type = \"symmetry\" }";
    // ρΓ is 1 in the water and 0.12 in the air
    let more = "[mesh.generate.segments]\ny = [{ to = 0.5, cells = 20 }, { to = 1.0, cells = 2 }]\n\
                [scalars.dye]\ndiffusivity = 1e-3\ninitial = 0.5\n\
                [vof.scalar_diffusivity]\ndye = [1e-3, 0.1]\n\
                [time]\nscheme = \"bdf1\"\ntime_step = 1e5\nsteps = 1\n";
    let wall = |c: f64| format!("{{ type = \"wall\", scalar = {{ dye = {{ value = {c:?} }} }} }}");
    let (below, above) = (wall(1.0), wall(0.0));
    let text = water_box([0.04, 1.0], [1, 22], 0.5, [SYM, SYM, &below, &above], more);
    let (_, r) = to_step(&text, "dye2", 6, None);
    let c = scalar_field(&r, 0);
    let flux = 1.0 / (0.5 / 1.0 + 0.5 / 0.12);
    let mut worst = 0.0_f64;
    for (j, c) in c.iter().enumerate() {
        let exact = if j < 20 {
            1.0 - flux * (j as f64 + 0.5) * 0.025
        } else {
            flux * (1.0 - (0.5 + 0.25 * (j as f64 - 19.5))) / 0.12
        };
        worst = worst.max((c - exact).abs());
    }
    eprintln!("dye through two layers: off by {worst:.2e}");
    assert!(worst < 1e-6, "dye is off by {worst}");
}

/// Water with a drop of a second fluid of density `rho2` in a ring between
/// two cylinders, all turning like a solid body with 10 rad/s, 0.02 s per
/// step of 0.001 s; `zones`: how the mesh or its frame turns.
#[cfg(feature = "hdf5")]
fn turning_ring(rho2: f64, annulus: &str, zones: &str, solver: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.annulus]
r_inner = 0.05
r_outer = 0.10
depth = 0.01
n_r = 16
rotor_layers = 8
{annulus}
[fluid]
density = 1000.0
viscosity = 0.01
[initial]
velocity = ["-10 * y", "10 * x", 0.0]
[vof]
[[vof.phase]]
name = "drop"
density = {rho2}
viscosity = 0.01
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 0.01
[[vof.region]]
shape = "sphere"
centre = [0.066, 0.0, 0.005]
radius = 0.012
{zones}
[boundary]
inner = {{ type = "wall", velocity = ["-10 * y", "10 * x", 0.0] }}
outer = {{ type = "wall", velocity = ["-10 * y", "10 * x", 0.0] }}
zmin = {{ type = "symmetry" }}
zmax = {{ type = "symmetry" }}
[solver]
algorithm = "piso"
{solver}
[solver.pressure]
tolerance = 1e-11
[time]
scheme = "bdf1"
time_step = 2e-3
steps = 1
[output]
fields_every = 0
[verification]
require_convergence = false
"#
    )
}

/// The middle of the cells of phase 1 in the last row of `vof.csv` of the
/// run `name`: angle and radius.
#[cfg(feature = "hdf5")]
fn centre(name: &str) -> [f64; 2] {
    let (head, rows) = vof_rows(&out(name));
    let at = |h: &str| head.iter().position(|x| x == h).unwrap();
    let l = rows.last().unwrap();
    let mid = |a: &str, b: &str| 0.5 * (l[at(a)] + l[at(b)]);
    let (x, y) = (mid("x_min", "x_max"), mid("y_min", "y_max"));
    [y.atan2(x), x.hypot(y)]
}

/// Solid-body rotation: a drop stays in the cells of a frame that turns with
/// the fluid, and in those of a rotor that slides along the stator; seen
/// from a rotor of another speed it goes round with the fluid.
#[cfg(feature = "hdf5")]
#[test]
fn drop_goes_round_with_rotating_zones() {
    const ONE: &str = "n_theta = 64";
    const TWO: &str = "n_theta = 64\nn_theta_stator = 80";
    const IMPLICIT: &str = "extrapolation = false\nouter_iterations = 3";
    let frame =
        |w: f64, zone: &str| format!("[[mrf]]\n{zone}axis = [0.0, 0.0, 1.0]\nomega = {w:?}\n");
    let slide = |w: f64| {
        format!(
            "[[sliding]]\nzone = \"rotor\"\naxis = [0.0, 0.0, 1.0]\nomega = {w:?}\n\
             rotor_interface = \"rotor_interface\"\nstator_interface = \"stator_interface\"\n"
        )
    };
    let steps = 100;
    let mut r = Vec::new();
    for (name, text) in [
        ("ring_still", turning_ring(1000.0, ONE, "", "")),
        (
            "ring_frame",
            turning_ring(1000.0, ONE, &frame(10.0, ""), ""),
        ),
        (
            "ring_slide",
            turning_ring(1000.0, TWO, &slide(10.0), IMPLICIT),
        ),
        (
            "ring_slide_slow",
            turning_ring(1000.0, TWO, &slide(4.0), IMPLICIT),
        ),
        (
            "ring_light",
            turning_ring(900.0, TWO, &slide(4.0), IMPLICIT),
        ),
        ("ring_light_still", turning_ring(900.0, ONE, "", "")),
    ] {
        let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
        c.time.as_mut().unwrap().steps = Some(steps);
        run(&c, name, &out(name), |_| {}).unwrap();
        let ([angle, radius], (volume, clipped)) = (centre(name), volume_account(name));
        eprintln!("{name}: angle {angle:.3}, radius {radius:.4} m, volume {volume:.1e}");
        // with the frame the drop stands still in the rotating coordinates
        let want = if name == "ring_frame" { 0.0 } else { 2.0 };
        assert!((angle - want).abs() < 0.06, "{name}: angle {angle}");
        assert!(
            volume.abs() < 1e-10 && clipped < 1e-8,
            "{name}: volume {volume:e}"
        );
        r.push(radius);
        assert!((0.055..0.071).contains(&radius), "{name}: radius {radius}");
    }
    // the light drop moves to the axis, on the turning mesh as on the still one
    assert!(r[0] - r[5] > 3e-3 && (r[4] - r[5]).abs() < 3e-3, "{r:?}");
}
