//! Checks of the chemistry of SF2: the analytic Jacobian against finite
//! differences, the detailed balance of the equilibrium constants, the
//! Gibbs equilibrium against the adiabatic flame temperature, the reactor
//! against the equilibrium, element conservation.

use super::equilibrium;
use super::mechanism::Mechanism;
use super::reactor::{self, ReactorCase, ReactorSection};
use foehncraft_kernels::chemistry as kc;
use std::collections::BTreeMap;

fn map(v: &[(&str, f64)]) -> BTreeMap<String, f64> {
    v.iter().map(|(k, x)| (k.to_string(), *x)).collect()
}

fn air_methane(mech: &str, phi: f64, t: f64, end: f64) -> ReactorCase {
    air_fuel(mech, &[("CH4", 1.0)], phi, t, end)
}

fn air_fuel(mech: &str, fuel: &[(&str, f64)], phi: f64, t: f64, end: f64) -> ReactorCase {
    ReactorCase {
        reactor: ReactorSection {
            mechanism: mech.into(),
            pressure: 101_325.0,
            temperature: t,
            end_time: end,
            mole_fractions: None,
            mass_fractions: None,
            equivalence_ratio: Some(phi),
            fuel: Some(map(fuel)),
            oxidiser: Some(map(&[("O2", 0.21), ("N2", 0.79)])),
            samples: 200,
            spacing: reactor::Spacing::Linear,
            integrator: Default::default(),
            check: None,
        },
    }
}

/// A partly burnt state of the mechanism (the equilibrium at 2000 K mixed
/// with the fresh gas), so that radicals and every reaction are active.
fn partly_burnt(m: &Mechanism, t: f64) -> Vec<f64> {
    partly_burnt_of(m, &[("CH4", 1.0)], t, 101_325.0)
}

/// As [`partly_burnt`] for the fuel `fuel` with air at the pressure `p`.
fn partly_burnt_of(m: &Mechanism, fuel: &[(&str, f64)], t: f64, p: f64) -> Vec<f64> {
    let c = air_fuel(&m.name, fuel, 1.0, 300.0, 1.0);
    let x0 = reactor::mixture(m, &c.reactor).unwrap();
    let y0 = reactor::mass_of_mole(m, &x0);
    let eq = equilibrium::tp(m, &y0, 2000.0, p, None).unwrap();
    let mut z: Vec<f64> = y0
        .iter()
        .zip(&eq.mass_fractions)
        .map(|(a, b)| 0.5 * a + 0.5 * b)
        .collect();
    z.push(t);
    z
}

#[test]
fn the_analytic_jacobian_matches_finite_differences() {
    for (mech, t) in [
        ("gri30", 1600.0),
        ("gri30", 900.0),
        ("jones-lindstedt-4", 1700.0),
        ("westbrook-dryer-2", 1700.0),
        ("westbrook-dryer-oxy", 1700.0),
        ("jones-lindstedt-oxy", 1700.0),
        ("westbrook-dryer-oxy-h2", 1700.0),
        ("westbrook-dryer-oxy-h2", 1100.0),
        ("fuel-gas-gri-refit", 1700.0),
        ("fuel-gas-gri-refit", 1100.0),
    ] {
        let m = Mechanism::load(mech, None).unwrap();
        let z = partly_burnt(&m, t);
        check_jacobian(&m, &z, 101_325.0);
    }
}

/// The hydrogen and ammonia mechanisms of stage H0 (the Lund model), at 1
/// atm and 20 atm, where the PLOG rates of the ammonia set interpolate
/// between their pressures: hot and near ignition.
#[test]
fn the_jacobian_of_the_hydrogen_and_ammonia_mechanisms_matches_finite_differences() {
    for p in [101_325.0, 20.0 * 101_325.0] {
        for t in [1000.0, 1700.0] {
            let m = Mechanism::load("konnov-h2", None).unwrap();
            let z = partly_burnt_of(&m, &[("H2", 1.0)], t, p);
            check_jacobian(&m, &z, p);
            let m = Mechanism::load("konnov-nh3", None).unwrap();
            let z = partly_burnt_of(&m, &[("NH3", 0.6), ("H2", 0.4)], t, p);
            check_jacobian(&m, &z, p);
        }
    }
}

/// The analytic Jacobian of the reactor right-hand side at the state `z`
/// (fractions, then T) against central differences, row-scaled.
fn check_jacobian(m: &Mechanism, z: &[f64], p: f64) {
    let mech = m.name.as_str();
    let prog = m.program();
    let n = m.len();
    let nz = n + 1;
    let t = z[n];
    let z = z.to_vec();
    let mut f = vec![0.0; nz];
    let mut jac = vec![0.0; nz * nz];
    let mut w = vec![0.0; kc::rhs_work_len(n)];
    assert!(kc::reactor_rhs(
        &prog,
        p,
        &z,
        &mut f,
        Some(&mut jac),
        &mut w
    ));
    let mut f2 = vec![0.0; nz];
    assert!(kc::reactor_rhs(&prog, p, &z, &mut f2, None, &mut w));
    assert_eq!(f, f2, "{mech}: f with and without the Jacobian");
    let (mut fp, mut fm) = (vec![0.0; nz], vec![0.0; nz]);
    // the scale of each row
    let mut worst: f64 = 0.0;
    for c in 0..nz {
        let h = if c == n {
            1e-4 * t
        } else {
            1e-6 * z[c].abs() + 1e-9
        };
        let mut zp = z.clone();
        let mut zm = z.clone();
        zp[c] += h;
        zm[c] -= h;
        kc::reactor_rhs(&prog, p, &zp, &mut fp, None, &mut w);
        kc::reactor_rhs(&prog, p, &zm, &mut fm, None, &mut w);
        for r in 0..nz {
            let fd = (fp[r] - fm[r]) / (2.0 * h);
            let an = jac[r * nz + c];
            // the row scale: the largest entry of the row
            let scale = (0..nz)
                .map(|k| jac[r * nz + k].abs() * if k == n { t } else { 1.0 })
                .fold(0.0, f64::max)
                .max(1e-30);
            let colw = if c == n { t } else { 1.0 };
            let e = (fd - an).abs() * colw / scale;
            worst = worst.max(e);
            assert!(
                e < 1e-4,
                "{mech} T = {t}: J[{r}][{c}] analytic {an:e}, differences {fd:e}"
            );
        }
    }
    eprintln!("{mech} at {t} K: largest scaled Jacobian error {worst:.2e}");
}

#[test]
fn reversible_reactions_stop_at_the_gibbs_equilibrium() {
    // at the Gibbs equilibrium the net rate of every reversible reaction
    // of GRI-Mech vanishes: the equilibrium constants of the kinetics and
    // the minimisation agree
    let m = Mechanism::load("gri30", None).unwrap();
    let prog = m.program();
    let n = m.len();
    let c = air_methane("gri30", 1.0, 300.0, 1.0);
    let x0 = reactor::mixture(&m, &c.reactor).unwrap();
    let y0 = reactor::mass_of_mole(&m, &x0);
    for t in [1500.0, 2200.0] {
        let eq = equilibrium::tp(&m, &y0, t, 101_325.0, None).unwrap();
        let mut conc = vec![0.0; n];
        kc::concentrations(&m.data, 101_325.0, t, &eq.mass_fractions, &mut conc);
        // net and forward rates per reaction, one at a time
        for (j, rx) in m.reactions.iter().enumerate() {
            if rx.reversible == 0 {
                continue;
            }
            let one = kc::Program {
                reactions: std::slice::from_ref(rx),
                ..prog
            };
            let mut wdot = vec![0.0; n];
            let mut w = vec![0.0; kc::rates_work_len(n)];
            kc::rates(&one, t, &conc, &mut wdot, None, None, &mut w);
            let fwd = kc::Program {
                reactions: &[kc::Reaction {
                    reversible: 0,
                    ..*rx
                }],
                ..prog
            };
            let mut wf = vec![0.0; n];
            kc::rates(&fwd, t, &conc, &mut wf, None, None, &mut w);
            let k = prog.terms[rx.terms[0] as usize].species as usize;
            let rel = wdot[k].abs() / wf[k].abs().max(1e-300);
            assert!(
                rel < 1e-6,
                "T = {t}: reaction {} `{}` net/forward = {rel:e}",
                j + 1,
                m.equations[j]
            );
        }
    }
}

/// The adiabatic flame temperature of stoichiometric methane–air from 298
/// K at 1 atm with dissociation: 2226 K (S. R. Turns, 3rd ed., McGraw-Hill
/// 2012, chapter 2, with the JANAF data); within 10 K.
#[test]
fn adiabatic_flame_temperature_of_methane_and_air() {
    let m = Mechanism::load("gri30", None).unwrap();
    let c = air_methane("gri30", 1.0, 298.15, 1.0);
    let x0 = reactor::mixture(&m, &c.reactor).unwrap();
    let i = m.index("CH4").unwrap();
    assert!((x0[i] - 1.0 / 10.52).abs() < 1e-3, "{}", x0[i]);
    let y0 = reactor::mass_of_mole(&m, &x0);
    let eq = equilibrium::hp(&m, &y0, 298.15, 101_325.0).unwrap();
    assert!(
        (eq.temperature - 2226.0).abs() < 10.0,
        "T_ad = {}",
        eq.temperature
    );
    // the enthalpy is that of the fresh mixture
    let h0 = equilibrium::enthalpy(&m, &y0, 298.15);
    let h1 = equilibrium::enthalpy(&m, &eq.mass_fractions, eq.temperature);
    assert!((h1 - h0).abs() < 1e-6 * h0.abs().max(1e3));
    // CO and NO of the equilibrium at T_ad, of the order of 1e-3 (CO
    // 0.009, NO 0.002 by mole, Turns 2012, figure 2.14 shape): positive
    // and below 2 %
    for s in ["CO", "NO", "OH"] {
        let x = eq.mole_fractions[m.index(s).unwrap()];
        assert!(x > 1e-4 && x < 0.02, "{s}: {x}");
    }
}

#[test]
fn the_reactor_ends_at_the_equilibrium_and_conserves_the_elements() {
    // GRI-Mech from 1400 K: ignition, then the approach to equilibrium
    let c = air_methane("gri30", 1.0, 1400.0, 0.2);
    let r = reactor::run(&c, None).unwrap();
    assert!(r.ignition_delay.is_some());
    assert!(
        r.temperature_difference.abs() < 0.5,
        "T_end − T_eq = {}",
        r.temperature_difference
    );
    assert!(
        r.largest_mole_fraction_difference < 2e-4,
        "{}",
        r.largest_mole_fraction_difference
    );
    assert!(r.element_drift < 1e-9, "{}", r.element_drift);
    // the four-step mechanism ends at the equilibrium of its species
    let c = air_methane("jones-lindstedt-4", 1.0, 1400.0, 0.2);
    let r = reactor::run(&c, None).unwrap();
    assert!(
        r.temperature_difference.abs() < 1.0,
        "JL4 {}",
        r.temperature_difference
    );
    assert!(r.element_drift < 1e-9);
}

#[test]
fn reactor_inputs_are_checked() {
    let mut c = air_methane("gri30", 1.0, 1400.0, 0.01);
    c.reactor.mole_fractions = Some(map(&[("CH4", 1.0)]));
    assert!(reactor::run(&c, None).is_err());
    let mut c = air_methane("gri30", 1.0, 1400.0, 0.01);
    c.reactor.fuel = Some(map(&[("XYZ", 1.0)]));
    assert!(reactor::run(&c, None).is_err());
    let mut c = air_methane("gri30", 1.0, -3.0, 0.01);
    c.reactor.samples = 3;
    assert!(reactor::run(&c, None).is_err());
}

/// The two mechanisms of the Lund model (stage H0) as converted: their
/// species (N2 last, the closure of a flow), reactions and the PLOG rates
/// of the ammonia set.
#[test]
fn the_hydrogen_and_ammonia_mechanisms_load() {
    let h2 = Mechanism::load("konnov-h2", None).unwrap();
    assert_eq!(h2.len(), 11);
    assert_eq!(h2.reactions.len(), 39);
    assert_eq!(h2.species.last().map(String::as_str), Some("N2"));
    assert!(h2.plogs.is_empty());
    let nh3 = Mechanism::load("konnov-nh3", None).unwrap();
    assert_eq!(nh3.len(), 35);
    assert_eq!(nh3.reactions.len(), 346);
    assert_eq!(nh3.species.last().map(String::as_str), Some("N2"));
    let plog = nh3.reactions.iter().filter(|r| r.kind == kc::PLOG).count();
    assert_eq!(plog, 13);
    // every PLOG reaction has its rates sorted by pressure
    for r in nh3.reactions.iter().filter(|r| r.kind == kc::PLOG) {
        let v = &nh3.plogs[r.plog[0] as usize..r.plog[1] as usize];
        assert!(v.len() >= 2);
        assert!(v.windows(2).all(|w| w[0].ln_p <= w[1].ln_p));
    }
}

/// At the Gibbs equilibrium of hydrogen–air and ammonia–hydrogen–air at 1
/// and 20 atm the net rate of every reversible reaction vanishes, PLOG
/// reactions included: the equilibrium constants of the kinetics and the
/// minimisation agree.
#[test]
fn hydrogen_and_ammonia_reactions_stop_at_the_gibbs_equilibrium() {
    for (mech, fuel) in [
        ("konnov-h2", &[("H2", 1.0)][..]),
        ("konnov-nh3", &[("NH3", 0.6), ("H2", 0.4)][..]),
    ] {
        let m = Mechanism::load(mech, None).unwrap();
        let prog = m.program();
        let n = m.len();
        let c = air_fuel(mech, fuel, 1.0, 300.0, 1.0);
        let x0 = reactor::mixture(&m, &c.reactor).unwrap();
        let y0 = reactor::mass_of_mole(&m, &x0);
        for p in [101_325.0, 20.0 * 101_325.0] {
            let eq = equilibrium::tp(&m, &y0, 2000.0, p, None).unwrap();
            let t = 2000.0;
            let mut conc = vec![0.0; n];
            kc::concentrations(&m.data, p, t, &eq.mass_fractions, &mut conc);
            for (j, rx) in m.reactions.iter().enumerate() {
                if rx.reversible == 0 {
                    continue;
                }
                let one = kc::Program {
                    reactions: std::slice::from_ref(rx),
                    ..prog
                };
                let mut wdot = vec![0.0; n];
                let mut w = vec![0.0; kc::rates_work_len(n)];
                kc::rates(&one, t, &conc, &mut wdot, None, None, &mut w);
                let fwd = kc::Program {
                    reactions: &[kc::Reaction {
                        reversible: 0,
                        ..*rx
                    }],
                    ..prog
                };
                let mut wf = vec![0.0; n];
                kc::rates(&fwd, t, &conc, &mut wf, None, None, &mut w);
                let k = prog.terms[rx.terms[0] as usize].species as usize;
                if wf[k] == 0.0 {
                    continue;
                }
                let rel = wdot[k].abs() / wf[k].abs();
                assert!(
                    rel < 1e-6,
                    "{mech} p = {p}: reaction {} `{}` net/forward = {rel:e}",
                    j + 1,
                    m.equations[j]
                );
            }
        }
    }
}

/// The adiabatic flame temperature of stoichiometric hydrogen–air from
/// 298 K at 1 atm with dissociation: 2400 K (I. Glassman, R. A. Yetter,
/// Combustion, 4th ed., Academic Press 2008, appendix tables of flame
/// temperatures); within 25 K, the rounding of the table.
#[test]
fn adiabatic_flame_temperature_of_hydrogen_and_air() {
    let m = Mechanism::load("konnov-h2", None).unwrap();
    let c = air_fuel("konnov-h2", &[("H2", 1.0)], 1.0, 298.15, 1.0);
    let x0 = reactor::mixture(&m, &c.reactor).unwrap();
    let i = m.index("H2").unwrap();
    // 2 H2 + O2 + 3.76 N2: x_H2 = 2/(2 + 1/0.21)
    assert!((x0[i] - 2.0 / (2.0 + 1.0 / 0.21)).abs() < 1e-9, "{}", x0[i]);
    let y0 = reactor::mass_of_mole(&m, &x0);
    let eq = equilibrium::hp(&m, &y0, 298.15, 101_325.0).unwrap();
    assert!(
        (eq.temperature - 2400.0).abs() < 25.0,
        "T_ad = {}",
        eq.temperature
    );
    let h0 = equilibrium::enthalpy(&m, &y0, 298.15);
    let h1 = equilibrium::enthalpy(&m, &eq.mass_fractions, eq.temperature);
    assert!((h1 - h0).abs() < 1e-6 * h0.abs().max(1e3));
}

/// Hydrogen–air from 1100 K and ammonia–hydrogen–air from 1500 K at 1
/// atm ignite and end at the equilibrium of the mechanism, with the
/// elements conserved.
#[test]
fn hydrogen_and_ammonia_reactors_end_at_the_equilibrium() {
    for (mech, fuel, t0) in [
        ("konnov-h2", &[("H2", 1.0)][..], 1100.0),
        ("konnov-nh3", &[("NH3", 0.6), ("H2", 0.4)][..], 1500.0),
    ] {
        let c = air_fuel(mech, fuel, 1.0, t0, 0.2);
        let r = reactor::run(&c, None).unwrap();
        assert!(r.ignition_delay.is_some(), "{mech}");
        assert!(
            r.temperature_difference.abs() < 0.5,
            "{mech}: T_end − T_eq = {}",
            r.temperature_difference
        );
        assert!(
            r.largest_mole_fraction_difference < 2e-4,
            "{mech}: {}",
            r.largest_mole_fraction_difference
        );
        assert!(r.element_drift < 1e-9, "{mech}: {}", r.element_drift);
    }
}

/// Stage H4: the production and the destruction of NO in a partly burnt
/// hydrogen–air state at 2200 K have their signs and add up to the net
/// rate of the mechanism.
#[test]
fn the_production_split_of_no_adds_up_to_its_net_rate() {
    let m = Mechanism::load("konnov-nh3", None).unwrap();
    let prog = m.program();
    let n = m.len();
    let k = m.index("NO").unwrap();
    let p = 101_325.0;
    let mut work = vec![0.0; kc::rates_work_len(n)];
    let mut c = vec![0.0; n];
    let mut wdot = vec![0.0; n];
    let z = partly_burnt_of(&m, &[("H2", 1.0)], 2200.0, p);
    kc::concentrations(prog.species, p, z[n], &z[..n], &mut c);
    kc::rates(&prog, z[n], &c, &mut wdot, None, None, &mut work);
    let (made, used) = kc::production_split(&prog, z[n], &c, k, &mut work);
    assert!(made > 0.0 && used < 0.0, "{made} {used}");
    assert!(
        ((made + used) - wdot[k]).abs() <= 1e-10 * made.max(-used),
        "{made} + {used} against {}",
        wdot[k]
    );
    // a species no reaction touches has neither
    let ar = m.index("AR").unwrap();
    assert_eq!(
        kc::production_split(&prog, z[n], &c, ar, &mut work),
        (0.0, 0.0)
    );
}
