//! The single-source tracking kernel of the parcel pass (GPU plan G8):
//! every parcel it finishes has the outcome of the general tracker in
//! every bit (position, velocity, temperature, cell, fate, exchange
//! records, weight and wall impulses), on hexahedral, tetrahedral and
//! polyhedral meshes, one way and two way, with rebound, mirror, stick and
//! escape boundaries, with heat exchange and with turbulent dispersion
//! (eddies of all lifetimes, in space and in a plane) and with drops that
//! evaporate, vanish or take up vapour (water and a library liquid, both
//! models, the film by the 1/3 rule and the gas at the drop); and it
//! finishes nearly all of them.

use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CouplingMode, Dispersion, Env, EvaporationModel, Film, Gas,
    GasState, Injector, Spray, SpraySection, Tracker, Vapour, ideal_gas_species,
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
    // passes checked in rounds, their rounds, the most rounds of a pass
    let mut rounds = [0usize; 3];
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
                tracker: Tracker::Kernel,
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
            // array of the kernel holds 64)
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
                // the rounds of a device with little room: the parcels go
                // on where a round ended, with the same bits
                if n % 2 == 0 {
                    let room = [2 + n % 3, 1 + n % 2];
                    let [done2, _, differ, r] =
                        sp.kernel_rounds_check(&env, &gas, (t0, dt), room).unwrap();
                    assert_eq!(
                        differ, 0,
                        "{kind:?} two-way {two_way} heat {heat} dispersion {turbulent} planar                          {planar} step {n}: {differ} of {done2} parcels differ after {r} rounds"
                    );
                    assert!(done2 >= done, "{done2} parcels in rounds, {done} in one go");
                    rounds[0] += 1;
                    rounds[1] += r;
                    rounds[2] = rounds[2].max(r);
                }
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
         {eddies} eddies of the parcels in the flow, {held} held; {} passes in {} rounds, \
         at most {}",
        finished[0], given_back[0], finished[1], given_back[1], rounds[0], rounds[1], rounds[2]
    );
    // parcels went on in later rounds
    assert!(rounds[1] > 2 * rounds[0] && rounds[2] > 3, "{rounds:?}");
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

/// Hot dry gas above, cool gas near its dew point below, with a slab that
/// carries no vapour at all.
struct Humid {
    turbulent: bool,
}

impl Gas for Humid {
    fn at(&self, cell: usize, x: [f64; 3]) -> GasState {
        let g = Swirl {
            heat: false,
            turbulent: self.turbulent,
            fine: false,
        }
        .at(cell, x);
        GasState {
            t: 300.0 + 350.0 * x[2].clamp(0.0, 1.0),
            cp: 1030.0,
            k: 0.035,
            // humid below z = 0.3 (the drops take up vapour there)
            y_v: if x[2] < 0.3 { 0.12 } else { 0.01 + 0.02 * x[0] },
            p0: 101_325.0,
            m_gas: 0.028_965,
            // no vapour diffusion in the slab y > 0.9: no evaporation
            diff: if x[1] > 0.9 { 0.0 } else { 2.6e-5 },
            ..g
        }
    }
}

fn gas_species(name: &str) -> foehncraft_kernels::species::Species {
    ideal_gas_species(
        include_str!("../../foehncraft-flow/data/species-gri30.toml"),
        name,
    )
    .unwrap()
}

#[test]
fn the_kernel_gives_the_bits_of_evaporating_drops() {
    let modes = [
        BoundaryMode::Rebound,
        BoundaryMode::Mirror,
        BoundaryMode::Stick,
        BoundaryMode::Escape,
    ];
    // (two way, Abramzon-Sirignano, film by the 1/3 rule, library liquid,
    // dispersion)
    let variants = [
        (false, false, false, false, false),
        (true, false, false, false, false),
        (true, true, true, false, false),
        (false, true, true, false, true),
        (true, true, true, true, false),
        (true, false, false, true, true),
    ];
    let (mut finished, mut given_back) = (0, 0);
    let (mut gone, mut grown, mut evaporated) = (0, 0, 0.0);
    let mut rounds = [0usize; 3];
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly] {
        for (two_way, abramzon, film, library, turbulent) in variants {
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
            let d0 = 40e-6;
            let mut cfg = SpraySection {
                injectors: vec![Injector {
                    name: "a".into(),
                    position: [0.3, 0.5, 0.2],
                    direction: [1.0, 0.2, 0.5],
                    speed: 6.0,
                    half_angle: 40.0,
                    mass_flow: 1e-5,
                    diameter: d0,
                    size: None,
                    parcels_per_second: 3000.0,
                    start: 0.0,
                    end: None,
                    temperature: Some(if library { 330.0 } else { 300.0 }),
                    ..Default::default()
                }],
                tracker: Tracker::Kernel,
                ..SpraySection::default()
            };
            if library {
                cfg.liquid.library = Some("n-heptane".into());
                cfg.liquid.temperature = 330.0;
                cfg.liquid.apply_library().unwrap();
            }
            cfg.liquid.vapour = Some("H2O".into());
            cfg.evaporation.model = if abramzon {
                EvaporationModel::AbramzonSirignano
            } else {
                EvaporationModel::RanzMarshall
            };
            cfg.evaporation.film = if film { Film::OneThird } else { Film::FarField };
            if two_way {
                cfg.coupling.mode = CouplingMode::TwoWay;
            }
            if turbulent {
                cfg.dispersion = Dispersion::EddyLifetime;
            }
            let rules: Vec<BoundaryRule> = (0..m.boundaries.len())
                .map(|b| BoundaryRule {
                    mode: modes[if b < 4 { b % 2 } else { b % 4 }],
                    e_normal: 0.8,
                    e_tangential: 0.9,
                })
                .collect();
            let mut sp = Spray::new(&cfg, &env, rules, [0.0, 0.0, -9.81]).unwrap();
            // (the vapour of the test is water vapour for both liquids: the
            // kernel takes any species)
            sp.set_vapour(Some(Vapour::water()));
            sp.set_carrier(vec![(gas_species("N2"), 0.77), (gas_species("O2"), 0.23)]);
            assert!(sp.evaporates() && sp.film_rule() == film);
            assert!(sp.kernel_tracks());
            let gas = Humid { turbulent };
            let dt = 0.01;
            let what = format!(
                "{kind:?} two-way {two_way} Abramzon-Sirignano {abramzon} film {film} library \
                 {library} dispersion {turbulent}"
            );
            for n in 0..30 {
                let t0 = n as f64 * dt;
                let [done, redo, differ] = sp.kernel_tracker_check(&env, &gas, t0, dt).unwrap();
                assert_eq!(
                    differ, 0,
                    "{what} step {n}: {differ} of {done} parcels differ"
                );
                finished += done;
                given_back += redo;
                // the rounds of a device with little room (the drops go on
                // with their diameter and their vapour)
                if n % 2 == 0 {
                    let room = [2 + n % 3, 1 + n % 2];
                    let [done2, _, differ, r] =
                        sp.kernel_rounds_check(&env, &gas, (t0, dt), room).unwrap();
                    assert_eq!(
                        differ, 0,
                        "{what} step {n}: {differ} of {done2} parcels differ after {r} rounds"
                    );
                    assert!(done2 >= done, "{done2} parcels in rounds, {done} in one go");
                    rounds[0] += 1;
                    rounds[1] += r;
                    rounds[2] = rounds[2].max(r);
                }
                let pass = sp.pass(&env, &gas, t0, dt).unwrap();
                let (k, all) = pass.kernel_parcels();
                assert_eq!((k as usize, all as usize), (done, done + redo));
                sp.commit(&env, pass, None);
            }
            assert!(sp.parcels.len() > 50, "{what}: {}", sp.parcels.len());
            gone += sp.tally.evaporated_parcels;
            evaporated += sp.tally.evaporated_mass;
            grown += sp.parcels.d.iter().filter(|&&d| d > d0 * 1.0001).count();
        }
    }
    println!(
        "kernel, evaporating drops: {finished} parcel tracks finished, {given_back} given back; \
         {gone} parcels evaporated completely, {grown} grew, {evaporated:.3e} kg vapour; \
         {} passes in {} rounds, at most {}",
        rounds[0], rounds[1], rounds[2]
    );
    assert!(rounds[1] > 2 * rounds[0] && rounds[2] > 3, "{rounds:?}");
    assert!(finished > 20_000, "{finished} parcels tracked");
    assert!(
        given_back * 20 < finished,
        "{given_back} of {finished} parcel tracks given back"
    );
    // drops that vanish, drops that take up vapour, and vapour in the sum
    assert!(
        gone > 100 && grown > 0 && evaporated > 0.0,
        "{gone} {grown} {evaporated}"
    );
}
