//! The single-source tracking kernel of the parcel pass (GPU plan G8):
//! every parcel it finishes has the outcome of the general tracker in
//! every bit (position, velocity, temperature, cell, fate, exchange
//! records, weight and wall impulses), on hexahedral, tetrahedral and
//! polyhedral meshes, one way and two way, with rebound, mirror, stick and
//! escape boundaries, with heat exchange and with turbulent dispersion
//! (eddies of all lifetimes, in space and in a plane); and it finishes
//! nearly all of them.

use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CouplingMode, Dispersion, Env, Gas, GasState, Injector, Spray,
    SpraySection,
};

struct Swirl {
    heat: bool,
    turbulent: bool,
    /// Short eddies: hundreds per step near z = 1.
    fine: bool,
}

impl Gas for Swirl {
    fn at(&self, _cell: usize, x: [f64; 3]) -> GasState {
        let mut g = GasState::isothermal([0.5 - x[1], x[0] - 0.5, 0.1], 1.2, 1.8e-5);
        if self.turbulent && x[0] > 0.15 {
            // eddies that outlive a step near z = 0 and get shorter with
            // z; none at all in the slab x < 0.15
            g.tke = 0.2 + x[0];
            g.eps = 2.0
                + if self.fine {
                    2e4 * x[2].max(0.0).powi(4)
                } else {
                    2e3 * x[2].max(0.0).powi(6)
                };
        }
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
    // without and with dispersion
    let mut finished = [0; 2];
    let mut given_back = [0; 2];
    let (mut eddies, mut held) = (0, 0);
    let variants = [
        (false, false, false, false),
        (true, false, false, false),
        (true, true, false, false),
        (false, true, false, false),
        (false, false, true, false),
        (true, true, true, false),
        (false, true, true, true),
        (true, false, true, true),
    ];
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly] {
        for (two_way, heat, turbulent, planar) in variants {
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
            if turbulent {
                cfg.dispersion = Dispersion::EddyLifetime;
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
            sp.set_planar(planar);
            assert!(sp.kernel_tracks());
            // (two way a parcel leaves a record per eddy, and the host
            // array of the kernel holds 16)
            let gas = Swirl {
                heat,
                turbulent,
                fine: !two_way,
            };
            let dt = 0.01;
            for n in 0..30 {
                let t0 = n as f64 * dt;
                let [done, redo, differ] = sp.kernel_tracker_check(&env, &gas, t0, dt).unwrap();
                assert_eq!(
                    differ, 0,
                    "{kind:?} two-way {two_way} heat {heat} dispersion {turbulent} planar {planar} \
                     step {n}: {differ} of {done} parcels differ"
                );
                finished[usize::from(turbulent)] += done;
                given_back[usize::from(turbulent)] += redo;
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
            if turbulent {
                eddies += sp.parcels.eddy.iter().map(|e| e.n).sum::<u64>();
                held += sp.tally.held_eddies;
            }
        }
    }
    println!(
        "kernel: {} parcel tracks finished, {} given back; with dispersion {} and {}, \
         {eddies} eddies of the parcels in the flow, {held} held",
        finished[0], given_back[0], finished[1], given_back[1]
    );
    assert!(finished[0] > 20_000, "{finished:?} parcels tracked");
    // the kernel gives back only the parcels with more sub-steps than it
    // holds records, or a walk the general tracker has to search for
    assert!(
        given_back[0] * 20 < finished[0],
        "{given_back:?} of {finished:?} parcel tracks given back"
    );
    assert!(finished[1] > 20_000, "{finished:?} parcels tracked");
    assert!(
        given_back[1] * 20 < finished[1],
        "{given_back:?} of {finished:?} parcel tracks given back"
    );
    // eddies of every kind: entered by the thousand, and some parcels held
    // in the last eddy of a step (more than 32 in it, one way)
    assert!(eddies > 10_000 && held > 0, "{eddies} eddies, {held} held");
}
