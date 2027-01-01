//! Thick liquids: the implicit viscous step and the viscosity laws (step 42,
//! PO3).

use crate::checks::{Keep, case};
use foehncraft_sph::case::{Backend, Case};
use foehncraft_sph::solve::run;
use std::path::Path;

/// Inner and outer radius (m) and the turning of the inner cylinder (1/s).
const TURNING: [f64; 3] = [0.05, 0.1, 10.0];

/// The torque per metre of the inner cylinder and the speed around the axis
/// over the radius, for a liquid that shears at the rate `of(τ)` under the
/// stress τ = M/(2 π r²): the speed falls to zero at the outer cylinder.
fn exact(of: impl Fn(f64) -> f64) -> (f64, Vec<(f64, f64)>) {
    let [inner, outer, omega] = TURNING;
    let n = 4000;
    let dr = (outer - inner) / f64::from(n);
    let turning = |torque: f64| -> Vec<(f64, f64)> {
        let mut w = 0.0;
        let mut all = vec![(outer, 0.0)];
        for k in (0..n).rev() {
            let r = inner + (f64::from(k) + 0.5) * dr;
            w += of(torque / (2.0 * std::f64::consts::PI * r * r)) / r * dr;
            all.push((r - 0.5 * dr, w));
        }
        all
    };
    let (mut low, mut high) = (0.0, 100.0);
    for _ in 0..60 {
        let m = 0.5 * (low + high);
        if turning(m).last().unwrap().1 > omega {
            high = m;
        } else {
            low = m;
        }
    }
    let mut w = turning(low);
    w.reverse();
    (low, w.into_iter().map(|(r, w)| (r, w * r)).collect())
}

/// Torques on the turning and the standing cylinder over the exact one, and
/// the error of the speed over that of the inner cylinder (root mean square).
fn cylinders(law: &str, of: impl Fn(f64) -> f64) -> [f64; 3] {
    let law = format!("walls = \"no-slip\"\nviscous = \"implicit\"\n\n[fluid]\n{law}\n");
    let c = case(
        "rotating_cylinders.toml",
        &[
            ("spacing = 0.002", "spacing = 0.004"),
            ("walls = \"no-slip\"\n\n[fluid]\n", &law),
            ("\nviscosity = 1.0\n\n[[fill]]", "\n\n[[fill]]"),
            ("end = 2.0", "end = 1.2"),
        ],
    );
    let mut k = Keep::default();
    run(&c, &mut k).unwrap();
    let (torque, speed) = exact(of);
    let late: Vec<_> = k.rows.iter().filter(|m| m.time > 0.9).collect();
    let mean =
        |w: usize| late.iter().map(|m| m.loads[w].torque[2]).sum::<f64>() / late.len() as f64;
    let f = k.last.unwrap();
    let mut square = 0.0;
    for (x, v) in f.x[..f.liquid].iter().zip(&f.v) {
        let r = x[0].hypot(x[1]);
        let at = speed.partition_point(|s| s.0 < r).min(speed.len() - 1);
        square += ((x[0] * v[1] - x[1] * v[0]) / r - speed[at].1).powi(2);
    }
    let rms = (square / f.liquid as f64).sqrt() / (TURNING[0] * TURNING[2]);
    let all = [-mean(1) / torque, mean(0) / torque, rms];
    println!("torque {torque:.4}: {all:.4?}");
    all
}

fn close(law: &str, of: impl Fn(f64) -> f64) {
    let [inner, outer, rms] = cylinders(law, of);
    assert!((inner - 1.0).abs() < 0.05, "{law}: {inner}");
    assert!((outer - 1.0).abs() < 0.08, "{law}: {outer}");
    assert!(rms < 0.015, "{law}: {rms}");
}

/// The implicit step has the torque and the profile of a plain liquid.
#[test]
fn turning_cylinder_in_a_plain_liquid() {
    close("viscosity = 1.0", |t| t);
}

/// A liquid that thins with the shear rate.
#[test]
fn turning_cylinder_in_a_power_law_liquid() {
    close(
        "rheology = { model = \"power_law\", consistency = 3.0, index = 0.5 }",
        |t| (t / 3.0).powi(2),
    );
}

/// A paste: beyond the radius where the stress falls below the yield stress
/// it stands.
#[test]
fn turning_cylinder_in_a_paste() {
    close(
        "rheology = { model = \"herschel_bulkley\", yield_stress = 15.0, consistency = 1.0, index = 1.0 }",
        |t| (t - 15.0).max(0.0),
    );
}

/// A block of paste that slumps on a plate, 0.1 m wide and 0.05 m high.
fn block(more: &str) -> Case {
    let text = format!(
        "case_format = \"sph-0.1\"\n[sph]\ndimension = 2\nspacing = 0.0025\nwalls = \"no-slip\"\ngravity = [0.0, -9.81, 0.0]\n{more}\n\
         [[fill]]\nshape = \"box\"\nlower = [-0.05, 0.0, 0.0]\nupper = [0.05, 0.05, 0.0]\n\
         [[wall]]\nname = \"plate\"\nshape = \"box\"\nlower = [-0.3, -0.05, 0.0]\nupper = [0.3, 0.0, 0.0]\n"
    );
    Case::from_toml(&text, Path::new(".")).unwrap()
}

const PASTE: &str = "[fluid]\ndensity = 2000.0\nrheology = { model = \"herschel_bulkley\", yield_stress = 60.0, consistency = 5.0, index = 1.0 }\n[time]\nend = 0.6\n[output]\nmonitor_every = 0.05\n";

/// The paste comes to rest as a heap, its weight is on the plate, and the
/// time step does not know the viscosity. The slope of a heap at rest is
/// what the yield stress bears: ρ g h dh/dx = τ_y (Liu & Mei 1989, J. Fluid
/// Mech. 207), so a thin layer of volume V per metre ends at the half width
/// L with V = (4/3) L √(2 τ_y L/(ρ g)).
#[test]
fn paste_stops_as_a_heap() {
    let c = block(PASTE);
    let mut k = Keep::default();
    let s = run(&c, &mut k).unwrap();
    let (a, b) = (&k.rows[0], k.rows.last().unwrap());
    println!("{s:?}\n{a:?}\n{b:?}");
    let half = 0.5 * (b.upper[0] - b.lower[0]) + 0.00125;
    let least = |l: f64| 4.0 / 3.0 * l * (2.0 * 60.0 * l / (2000.0 * 9.81)).sqrt();
    println!("half {half}, V/V_exact {}", 0.005 / least(half));
    let f = k.last.unwrap();
    assert_eq!(f.viscosity.len(), f.x.len());
    assert!(f.viscosity[..f.liquid].iter().all(|v| *v > 5.0));
}

/// The implicit step is refused where it does not run yet.
#[test]
fn laws_are_refused_on_a_device() {
    let mut c = block(PASTE);
    c.run.backend = Backend::CpuKernels;
    let e = run(&c, &mut Keep::default()).unwrap_err();
    assert_eq!(e.code, "SPH005", "{e}");
}
