//! The single-source tracking kernel of the parcel pass (GPU plan G8):
//! every parcel it finishes has the outcome of the general tracker in
//! every bit (position, velocity, temperature, cell, fate, exchange
//! records, weight and wall impulses), on hexahedral, tetrahedral and
//! polyhedral meshes, one way and two way, with rebound, mirror, stick and
//! escape boundaries and with heat exchange; and it finishes nearly all of
//! them.

use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CouplingMode, Env, Gas, GasState, Injector, Spray, SpraySection,
};

struct Swirl {
    heat: bool,
}

impl Gas for Swirl {
    fn at(&self, _cell: usize, x: [f64; 3]) -> GasState {
        let g = GasState::isothermal([0.5 - x[1], x[0] - 0.5, 0.1], 1.2, 1.8e-5);
        if self.heat {
            GasState {
                t: 500.0 + 100.0 * x[0] - 50.0 * x[2],
                cp: 1030.0,
                k: 0.04,
                ..g
            }
        } else {
            g
        }
    }
}

#[test]
fn the_kernel_gives_the_bits_of_the_general_tracker() {
    let modes = [
        BoundaryMode::Rebound,
        BoundaryMode::Mirror,
        BoundaryMode::Stick,
        BoundaryMode::Escape,
    ];
    let mut finished = 0;
    let mut given_back = 0;
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly] {
        for (two_way, heat) in [(false, false), (true, false), (true, true), (false, true)] {
            let mut s = BoxSpec::new(kind, 3, [5, 5, 5]);
            s.lower = [0.0; 3];
            s.upper = [1.0; 3];
            s.perturb = 0.2;
            let m = s.generate().unwrap();
            let geo = Geometry::compute(&m);
            let loc = Locator::new(&m, &geo);
            let env = Env {
                mesh: &m,
                geo: &geo,
                loc: &loc,
            };
            let mut cfg = SpraySection {
                injectors: vec![Injector {
                    name: "a".into(),
                    position: [0.3, 0.5, 0.2],
                    direction: [1.0, 0.2, 0.5],
                    speed: 6.0,
                    half_angle: 40.0,
                    mass_flow: 1e-3,
                    diameter: 300e-6,
                    size: None,
                    parcels_per_second: 3000.0,
                    start: 0.0,
                    end: None,
                    temperature: None,
                    ..Default::default()
                }],
                ..SpraySection::default()
            };
            if two_way {
                cfg.coupling.mode = CouplingMode::TwoWay;
            }
            // every mode on some boundary, the first two on most
            let rules: Vec<BoundaryRule> = (0..m.boundaries.len())
                .map(|b| BoundaryRule {
                    mode: modes[if b < 4 { b % 2 } else { b % 4 }],
                    e_normal: 0.8,
                    e_tangential: 0.9,
                })
                .collect();
            let mut sp = Spray::new(&cfg, &env, rules, [0.0, 0.0, -9.81]).unwrap();
            assert!(sp.kernel_tracks());
            let gas = Swirl { heat };
            let dt = 0.01;
            for n in 0..30 {
                let t0 = n as f64 * dt;
                let [done, redo, differ] = sp.kernel_tracker_check(&env, &gas, t0, dt).unwrap();
                assert_eq!(
                    differ, 0,
                    "{kind:?} two-way {two_way} heat {heat} step {n}: {differ} of {done} parcels differ"
                );
                finished += done;
                given_back += redo;
                let pass = sp.pass(&env, &gas, t0, dt).unwrap();
                let (k, all) = pass.kernel_parcels();
                assert_eq!((k as usize, all as usize), (done, done + redo));
                sp.commit(&env, pass, None);
            }
            assert!(sp.parcels.len() > 100, "{kind:?}: {}", sp.parcels.len());
            assert!(
                sp.tally.rebounds > 0,
                "{kind:?}: no parcel reached a wall, the test is too weak"
            );
        }
    }
    println!("kernel: {finished} parcel tracks finished, {given_back} given back");
    assert!(finished > 20_000, "{finished} parcels tracked");
    // the kernel gives back only the parcels with more sub-steps than it
    // holds records, or a walk the general tracker has to search for
    assert!(
        given_back * 20 < finished,
        "{given_back} of {finished} parcel tracks given back"
    );
}
