//! Wet solid parcels (sugar drying, variant A): sucrose crystals with a
//! film of saturated sucrose solution in a closed adiabatic box of hot dry
//! air, one cell that the test solves itself (as `tests/evaporation.rs`).
//!
//! - the water (vapour of the gas plus film water) and the energy (gas plus
//!   parcels, the parcels with their heat of solution) are kept to
//!   round-off at every step with the two-way coupling;
//! - the crystals dry, the dissolved sugar crystallises onto the cores, and
//!   no parcel disappears (a dry core stays);
//! - the box ends near the equilibrium of the film with the humid air: the
//!   gas cools by the latent heat it gave, the parcels and the gas meet.

use foehncraft_kernels::evaporation::{surface_fraction, water};
use foehncraft_mesh::Geometry;
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::locate::Locator;
use foehncraft_particles::{
    BoundaryMode, BoundaryRule, CouplingMode, Delta, Env, EvaporationModel, Gas, GasState,
    Injector, Spray, SpraySection, Vapour,
    config::{FeedFilm, WetSolid},
};

const P0: f64 = 101_325.0;
const M_AIR: f64 = 0.028_965;
const CP_AIR: f64 = 1005.0;

struct Cell {
    t: f64,
    y: f64,
    rho: f64,
}

impl Gas for Cell {
    fn at(&self, _: usize, _: [f64; 3]) -> GasState {
        GasState {
            void: 1.0,
            u: [0.0; 3],
            rho: self.rho,
            mu: 1.85e-5,
            t: self.t,
            cp: CP_AIR,
            k: 0.026,
            tke: 0.0,
            eps: 0.0,
            y_v: self.y,
            p0: P0,
            m_gas: M_AIR,
            diff: 2.5e-5,
        }
    }
}

fn one_cell(edge: f64) -> (foehncraft_mesh::Mesh, Geometry) {
    let mut s = BoxSpec::new(Kind::Hex, 3, [1, 1, 1]);
    s.lower = [0.0; 3];
    s.upper = [edge; 3];
    let m = s.generate().unwrap();
    let g = Geometry::compute(&m);
    (m, g)
}

#[allow(clippy::too_many_arguments)]
fn spray(
    env: &Env,
    edge: f64,
    mass: f64,
    dt: f64,
    d: f64,
    temp: f64,
    wet: WetSolid,
    speed: f64,
) -> Spray {
    let mut cfg = SpraySection {
        injectors: vec![Injector {
            name: "feed".into(),
            position: [0.5 * edge; 3],
            direction: [1.0, 0.0, 0.0],
            speed,
            half_angle: 0.0,
            mass_flow: mass / dt,
            diameter: d,
            size: None,
            parcels_per_second: 20.0 / dt,
            start: 0.0,
            end: Some(dt),
            temperature: Some(temp),
            ..Default::default()
        }],
        ..SpraySection::default()
    };
    cfg.coupling.mode = CouplingMode::TwoWay;
    cfg.liquid.vapour = Some("H2O".into());
    cfg.liquid.density = 998.0;
    cfg.liquid.specific_heat = 4180.0;
    cfg.evaporation.model = EvaporationModel::RanzMarshall;
    cfg.wet_solid = Some(wet);
    let rules = vec![
        BoundaryRule {
            mode: BoundaryMode::Rebound,
            e_normal: 0.5,
            e_tangential: 0.5,
        };
        env.mesh.boundaries.len()
    ];
    let mut sp = Spray::new(&cfg, env, rules, [0.0; 3]).unwrap();
    sp.set_vapour(Some(Vapour::water()));
    sp.set_surface_pressure(P0).unwrap();
    sp
}

/// What a closed box run leaves.
struct Boxed {
    sp: Spray,
    t: f64,
    y: f64,
    water0: f64,
    core0: f64,
    film: f64,
    cores: f64,
}

/// `mass` kg of wet solid of `d` at 320 K in 20 parcels at `speed` into a
/// closed 2 cm box of dry air at 370 K, two-way, for `t_end` s; the water
/// (vapour, films and deposits) and, without deposits, the energy are kept
/// to round-off at every step.
fn closed_box(wet: WetSolid, d: f64, mass: f64, speed: f64, t_end: f64) -> Boxed {
    let edge = 0.02;
    let (m, geo) = one_cell(edge);
    let loc = Locator::new(&m, &geo);
    let env = Env {
        mesh: &m,
        geo: &geo,
        loc: &loc,
    };
    let dt = 2e-3;
    let t0 = 370.0;
    let vol = geo.cell_volume[0];
    let rho0 = P0 * M_AIR / (8.314_462_618 * t0);
    let m_air = rho0 * vol;
    let mut sp = spray(&env, edge, mass, dt, d, 320.0, wet, speed);
    let liq = sp.config().liquid.clone();
    let c_l = liq.specific_heat;
    let wv = Vapour::water();
    let hv = |t: f64| {
        c_l * t + liq.latent_heat + wv.h(t)
            - wv.h(liq.latent_heat_temperature)
            - c_l * (t - liq.latent_heat_temperature)
    };
    let cpv = |t: f64| wv.cp(t);
    let mut m_v = 0.0;
    let mut e_g = m_air * CP_AIR * t0;
    let temp = |e: f64, mv: f64| {
        let mut t = 350.0;
        for _ in 0..50 {
            let f = m_air * CP_AIR * t + mv * hv(t) - e;
            let df = m_air * CP_AIR + mv * cpv(t);
            t -= f / df;
        }
        t
    };
    let (mut t, mut y) = (t0, 0.0);
    let mut first = None;
    let mut water0 = 0.0;
    let mut core0 = 0.0;
    let steps = (t_end / dt).round() as usize;
    for n in 0..steps {
        let gas = Cell {
            t,
            y,
            rho: rho0 * t0 / t,
        };
        let pass = sp.pass(&env, &gas, n as f64 * dt, dt).unwrap();
        let s = pass.sources.clone();
        let (ev, bv, h, g, vh) = match s.cells.first() {
            Some(_) => (
                s.vapour[0],
                s.vapour_slope[0],
                s.heat[0],
                s.heat_slope[0],
                s.vapour_slope_h[0],
            ),
            None => (0.0, 0.0, 0.0, 0.0, 0.0),
        };
        let (mut y1, mut t1) = (y, t);
        for _ in 0..100 {
            let vap = ev - bv * (y1 - y);
            let heat = h - g * (t1 - t) - vh * (y1 - y);
            let mv1 = m_v + vap;
            y1 = mv1 / (m_air + mv1);
            t1 = temp(e_g + heat, mv1);
        }
        let (dy, dtemp) = (y1 - y, t1 - t);
        sp.commit(
            &env,
            pass,
            Some(&|_| Delta {
                u: [0.0; 3],
                t: dtemp,
                y: dy,
            }),
        );
        let vap = ev - bv * dy;
        let heat = h - g * dtemp - vh * dy;
        m_v += vap;
        e_g += heat;
        t = temp(e_g, m_v);
        y = m_v / (m_air + m_v);
        let film: f64 = (0..sp.parcels.len())
            .map(|i| sp.parcels.count[i] * sp.parcels.wet[i].water)
            .sum();
        let cores: f64 = (0..sp.parcels.len())
            .map(|i| sp.parcels.count[i] * sp.parcels.wet[i].core)
            .sum();
        let deposit: f64 = sp.tally.wet.iter().map(|w| w.water_kg).sum();
        let stuck: f64 = sp.tally.wet.iter().map(|w| w.deposited_kg).sum();
        let water = m_v + film + deposit;
        let energy = e_g + sp.enthalpy();
        if first.is_none() {
            water0 = film + m_v;
            core0 = cores;
        }
        let (w0, e0) = *first.get_or_insert((water, energy));
        assert!(
            (water - w0).abs() < 1e-11 * w0,
            "step {n}: water {water:e} against {w0:e}"
        );
        // the deposits take their enthalpy out of the box
        if stuck == 0.0 {
            assert!(
                (energy - e0).abs() < 1e-11 * e0,
                "step {n}: energy {energy:e} against {e0:e}"
            );
        }
    }
    let film: f64 = (0..sp.parcels.len())
        .map(|i| sp.parcels.count[i] * sp.parcels.wet[i].water)
        .sum();
    let cores: f64 = (0..sp.parcels.len())
        .map(|i| sp.parcels.count[i] * sp.parcels.wet[i].core)
        .sum();
    Boxed {
        sp,
        t,
        y,
        water0,
        core0,
        film,
        cores,
    }
}

#[test]
fn wet_sugar_crystals_dry_in_a_closed_box_with_water_and_energy_kept() {
    let wet = WetSolid {
        moisture: 0.01,
        ..WetSolid::default()
    };
    let Boxed {
        sp,
        t,
        y,
        water0,
        core0,
        film,
        cores,
    } = closed_box(wet, 600e-6, 2e-6, 1e-4, 20.0);
    let t0 = 370.0;
    assert_eq!(sp.parcels.len(), 20, "every crystal stays");
    assert!(film < 0.5 * water0, "film water {film:e} of {water0:e}");
    assert!(cores > core0, "the film crystallised onto the cores");
    // the vapour is far below saturation at the end: the gas cooled by the
    // latent heat of the film water only (a few kelvin)
    let ysat = surface_fraction(water::saturation_pressure(t), P0, water::MOLAR_MASS, M_AIR);
    assert!(y < ysat, "Y {y}, saturation {ysat}");
    assert!(t < t0 && t > t0 - 30.0, "gas {t} K");
    let tp = sp.parcels.temp.iter().copied().fold(0.0, f64::max);
    assert!((tp - t).abs() < 5.0, "crystals {tp} K, gas {t} K");
    eprintln!(
        "wet sugar box: gas {t:.3} K, Y {y:.3e}, film water {film:.3e} of {water0:.3e} kg, \
         crystallised {:.3e} kg",
        cores - core0
    );
}

#[test]
fn sugar_solution_droplets_dry_to_amorphous_shells_with_water_and_energy_kept() {
    // 2e-8 kg of 30 % sucrose solution in 50 µm droplets: no core, the
    // shell stops shrinking at 0.75 D₀ below X = 0.5
    let wet = WetSolid {
        film: FeedFilm::Solution,
        solids: 0.3,
        shrinkage_curve: vec![[0.0, 0.75], [0.5, 0.75], [2.0, 0.6]],
        ..WetSolid::default()
    };
    let d = 50e-6;
    let b = closed_box(wet, d, 2e-8, 1e-4, 2.0);
    let sp = &b.sp;
    assert_eq!(sp.parcels.len(), 20, "every particle stays");
    assert_eq!(b.cores, 0.0, "no core grows without one");
    assert!(
        b.film < 0.2 * b.water0,
        "film water {:e} of {:e}",
        b.film,
        b.water0
    );
    for i in 0..sp.parcels.len() {
        let w = &sp.parcels.wet[i];
        assert_eq!(w.d0, d);
        assert!(w.water < 0.5 * w.dissolved, "X {}", w.water / w.dissolved);
        // the shell: the diameter the parcel carries is 0.75 D₀
        let dp = sp.parcels.d[i];
        assert!((dp - 0.75 * d).abs() < 1e-9 * d, "D/D0 {}", dp / d);
    }
    eprintln!(
        "solution box: gas {:.3} K, Y {:.3e}, film water {:.3e} of {:.3e} kg",
        b.t, b.y, b.film, b.water0
    );
}

#[test]
fn fast_particles_are_captured_at_the_walls_with_their_water_booked() {
    // capture_speed above any wall speed: every particle stays at the
    // first wall it reaches, as a deposit of that wall
    let wet = WetSolid {
        moisture: 0.01,
        capture_speed: 100.0,
        ..WetSolid::default()
    };
    let b = closed_box(wet, 600e-6, 2e-6, 1.0, 0.1);
    let sp = &b.sp;
    assert_eq!(sp.parcels.len(), 0, "all deposited");
    let stuck: f64 = sp.tally.wet.iter().map(|w| w.deposited_kg).sum();
    let general: f64 = sp.tally.deposited_mass.iter().sum();
    assert!(
        stuck > 0.99 * 2e-6 && stuck <= 2e-6 * (1.0 + 1e-12),
        "{stuck:e}"
    );
    assert!(
        (stuck - general).abs() < 1e-12 * general,
        "{stuck:e} {general:e}"
    );
    let walls = sp.tally.wet.iter().filter(|w| w.deposited_kg > 0.0).count();
    assert!(walls >= 1);
}
