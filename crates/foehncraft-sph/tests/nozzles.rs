//! Liquid that comes in through nozzles (step 42, PO2).
use crate::checks::{Keep, case};
use foehncraft_sph::Error;
use foehncraft_sph::case::{Backend, Case};
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::{Frame, Monitor, Observer, resume, run};

fn coarse_jet(end: f64) -> Case {
    let mut c = case(
        "falling_jet.toml",
        &[("spacing = 0.001", "spacing = 0.00125")],
    );
    c.time.end = end;
    c.output.particles_every = 0.01;
    c
}

/// The particles that are free and those that left are the mass that the
/// nozzle poured, which is the integral of the flow but for a layer; the jet
/// falls and thins as a free jet.
#[test]
fn a_jet_keeps_its_mass_and_thins_in_free_fall() {
    /// Speed and squared radius in slices along the fall, over time.
    #[derive(Default)]
    struct Slices {
        v: [f64; 4],
        r2: [f64; 4],
        n: [f64; 4],
        times: f64,
        last: Option<(Frame, Monitor)>,
        m: Option<Monitor>,
    }
    const AT: [f64; 4] = [0.02, 0.04, 0.06, 0.08];
    impl Observer for Slices {
        fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
            self.m = Some(m.clone());
            Ok(())
        }
        fn frame(&mut self, f: &Frame) -> Result<(), Error> {
            if let Some(m) = &self.m {
                self.last = Some((f.clone(), m.clone()));
            }
            if f.time < 0.15 {
                return Ok(());
            }
            self.times += 1.0;
            for (x, v) in f.x.iter().zip(&f.v) {
                for (k, z) in AT.iter().enumerate() {
                    if (x[2] + z).abs() < 0.005 {
                        self.v[k] -= v[2];
                        self.r2[k] += x[0] * x[0] + x[1] * x[1];
                        self.n[k] += 1.0;
                    }
                }
            }
            Ok(())
        }
    }
    let c = coarse_jet(0.25);
    let mut o = Slices::default();
    let s = run(&c, &mut o).unwrap();
    let p = s.poured.unwrap();
    let m = 1000.0 * 0.00125_f64.powi(3);
    let layer = 50.0 * m;
    let asked = 0.0392699 * s.time;
    assert!((p.asked - asked).abs() < 1e-12, "{p:?}");
    assert!((p.poured - p.asked).abs() <= layer, "{p:?}");
    let (f, _) = o.last.unwrap();
    let free = f.nozzle[..f.liquid].iter().filter(|n| **n == 0).count();
    let out = (free + s.lost) as f64 * m;
    // (a layer is free from the step after the one that took it through)
    assert!((out - p.poured).abs() <= layer * 1.001, "{out} {p:?}");
    assert!(s.lost > 1000 && (p.left - s.lost as f64 * m).abs() < 1e-12);
    for (k, z) in AT.iter().enumerate() {
        let u = (0.25_f64 + 2.0 * 9.81 * z).sqrt();
        let v = o.v[k] / o.n[k];
        // (the liquid that bears tension is held back a little by that in the
        // nozzle, as if it fell a spacing and a half less)
        assert!((v / u - 1.0).abs() < 0.03, "z = {z}: {v} m/s for {u}");
        // the mean of r² of a round jet is a half of its radius squared
        let area = std::f64::consts::TAU * o.r2[k] / o.n[k];
        let want = 0.0392699 / 1000.0 / u;
        assert!((area / want - 1.0).abs() < 0.08, "z = {z}: {area} {want}");
        // the liquid in the slice carries the flow
        let flow = o.n[k] * m / o.times / 0.01 * v;
        assert!(
            (flow / 0.0392699 - 1.0).abs() < 0.03,
            "z = {z}: {flow} kg/s"
        );
    }
}

/// A restart keeps the bits of a run with a nozzle that moves, on the CPU
/// and with the GPU kernels, and these agree with the CPU solver; another
/// flow up to the restart is refused, another one after it is not.
#[test]
fn a_moving_nozzle_goes_on_from_a_restart() {
    #[derive(Default)]
    struct K(Keep, Vec<Checkpoint>);
    impl Observer for K {
        fn monitor(&mut self, m: &Monitor) -> Result<(), Error> {
            self.0.monitor(m)
        }
        fn frame(&mut self, f: &Frame) -> Result<(), Error> {
            self.0.frame(f)
        }
        fn checkpoint(&mut self, k: &Checkpoint) -> Result<(), Error> {
            self.1.push(k.clone());
            Ok(())
        }
    }
    let file = std::env::temp_dir().join(format!("sph-nozzle-{}.sph", std::process::id()));
    let mut ends = Vec::new();
    for backend in [Backend::Cpu, Backend::CpuKernels] {
        let mut c = case(
            "pour_row_on_plate.toml",
            &[
                ("spacing = 0.002", "spacing = 0.0025"),
                ("[0.05, 0.03]", "[0.01, 0.06]"),
                ("[1.75, 0.03]", "[1.75, 0.06]"),
            ],
        );
        c.time.end = 0.12;
        c.output.restart_every = 0.05;
        c.output.particles_every = 0.0;
        c.run.backend = backend;
        let mut a = K::default();
        let sa = run(&c, &mut a).unwrap();
        let k = &a.1[0];
        assert!(k.head.particles < a.1[1].head.particles);
        k.write(&file).unwrap();
        let k = Checkpoint::read(&file).unwrap();
        let mut b = K::default();
        let sb = resume(&c, Some(k.clone()), &mut b).unwrap();
        assert_eq!(
            (sa.steps, sa.lists, sa.poured),
            (sb.steps, sb.lists, sb.poured)
        );
        assert!(a.1.last() == b.1.last(), "{backend:?}: other bits");
        let other = |t: &[[f64; 2]]| {
            let mut c = c.clone();
            c.nozzle[0].flow = foehncraft_sph::nozzle::Flow::Table(t.to_vec());
            resume(&c, Some(k.clone()), &mut Keep::default())
        };
        let e = other(&[[0.0, 0.0], [0.01, 0.05]]).unwrap_err();
        assert!(e.code == "SPH006" && e.message.contains("flow"), "{e}");
        other(&[[0.0, 0.0], [0.01, 0.06], [0.06, 0.06], [0.07, 0.0]]).unwrap();
        ends.push((a.0.rows.last().unwrap().clone(), sa.poured.unwrap()));
    }
    let _ = std::fs::remove_file(&file);
    let ((a, pa), (b, pb)) = (&ends[0], &ends[1]);
    // (the steps of the two differ in their last bits)
    assert!((pa.asked / pb.asked - 1.0).abs() < 1e-3, "{pa:?} {pb:?}");
    assert!(
        a.particles.abs_diff(b.particles) <= 3 * 13,
        "{} {}",
        a.particles,
        b.particles
    );
    assert!(
        (a.kinetic / b.kinetic - 1.0).abs() < 1e-3,
        "{} {}",
        a.kinetic,
        b.kinetic
    );
    for d in 0..3 {
        assert!((a.upper[d] - b.upper[d]).abs() < 2e-4 && (a.lower[d] - b.lower[d]).abs() < 2e-4);
    }
}

/// A second fluid is poured into a tank of another one: every particle has
/// the density and the mass of its fluid, on the CPU and with the kernels.
#[test]
fn a_nozzle_pours_another_fluid() {
    for backend in [Backend::Cpu, Backend::CpuKernels] {
        let mut c = case(
            "two_layers.toml",
            &[
                (
                    "density = 1.2\nviscosity = 1.8e-5",
                    "density = 900.0\nviscosity = 0.1",
                ),
                (
                    "\n[time]\n",
                    "\n[[nozzle]]\nname = \"n\"\nfluid = \"air\"\ndiameter = 0.1\nposition = [0.25, 0.4, 0.0]\nflow = 45.0\n\n[time]\n",
                ),
            ],
        );
        c.run.backend = backend;
        c.fill.remove(0);
        c.time.end = 0.02;
        let mut k = Keep::default();
        let s = run(&c, &mut k).unwrap();
        let f = k.last.unwrap();
        let fresh: Vec<usize> = (0..f.liquid)
            .filter(|i| f.id[*i] as usize >= s.particles)
            .collect();
        assert!(!fresh.is_empty());
        assert!((0..f.liquid).all(|i| (f.fluid[i] == 1) == fresh.contains(&i)));
        let p = s.poured.unwrap();
        assert!(p.left.abs() < 1e-9 && s.lost == 0, "{p:?}");
    }
}
