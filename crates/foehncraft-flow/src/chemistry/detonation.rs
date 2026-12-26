//! Detonation and the transition from a deflagration to it on cells far
//! coarser than the reaction zone (relief valve plan, stage RV6): the
//! induction-time model.
//!
//! The half-reaction zone of a hydrogen-air detonation is about 0.2 mm
//! long, a container is metres long. What the wave needs from the
//! chemistry is only when the gas behind the leading shock ignites; its
//! speed then follows from the conservation laws (Chapman and Jouguet).
//! So the detailed mechanism runs once, before the run, in 0D reactors, and
//! gives the ignition delay t_i(T, p, X_H2) as a table. The flow carries an
//! induction progress θ with the gas,
//!
//! ```text
//! ∂(ρθ)/∂t + ∇·(ρuθ) = ρ/t_i(T_u, p, X_H2),
//! ```
//!
//! and where θ reaches 1 the fuel of the cell burns within the excitation
//! time to the extent λ_eq(T, p, X_H2) of the reaction at equilibrium (the approach published by Ettner, Vollmer & Sattelmayer 2014, J.
//! Combustion, doi 10.1155/2014/686347, written here from the paper). The
//! flame-speed closure of [`super::deflagration`] acts beside it: a flame
//! compresses and heats the gas ahead of it until, somewhere, θ arrives
//! first. That is the transition from deflagration to detonation.
//!
//! **Fresh temperature.** A cell of a flame holds fresh and burnt gas, and
//! its mean temperature ignites nothing. An adiabatic flame leaves the
//! absolute enthalpy h (formation included) of the gas as it was, so the
//! fresh part of a cell has the temperature at which the unburnt mixture
//! has the h of the cell; in a cell without burnt gas it is the
//! temperature of the cell.
//!
//! **Dissociation.** Behind the wave of a stoichiometric mixture the gas is
//! near 3000 K and a part of the water stands as OH, H, O and H2; complete
//! reaction would give a wave 5 % too fast and a pressure 8 % too high. The
//! four species of the flow burn to the share λ_eq that has the enthalpy of
//! the full equilibrium, which rises again as the gas cools.
//!
//! **Checks.** [`chapman_jouguet`] gives the speed and the state of the
//! wave from the equation of state alone, for the products of the model
//! and for the equilibrium of the detailed mechanism.

use super::deflagration::{M_H2, M_H2O, M_O2};
use super::mechanism::{Mechanism, bad};
use super::{equilibrium, reactor};
use anyhow::Result;
use foehncraft_kernels::chemistry as kc;
use foehncraft_kernels::species::{R, Species};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// `[chemistry.detonation]` (stage RV6).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DetonationSection {
    /// The detailed mechanism of the ignition delays (default
    /// `"konnov-h2"`).
    #[serde(default = "mechanism_default")]
    pub mechanism: String,
    /// The time in which a cell burns once its induction is over (s,
    /// default 1e-6). It is shorter than the way of the wave through a
    /// cell of some millimetres.
    #[serde(default = "excitation_default")]
    pub excitation_time: f64,
}

fn mechanism_default() -> String {
    "konnov-h2".into()
}
fn excitation_default() -> f64 {
    1e-6
}

impl Default for DetonationSection {
    fn default() -> Self {
        Self {
            mechanism: mechanism_default(),
            excitation_time: excitation_default(),
        }
    }
}

impl DetonationSection {
    /// Checks the numbers.
    pub fn check(&self) -> Result<()> {
        if !(self.excitation_time.is_finite() && self.excitation_time > 0.0) {
            return Err(bad(
                "chemistry.detonation.excitation_time",
                "`chemistry.detonation.excitation_time` must be positive (s)",
            ));
        }
        Ok(())
    }
}

/// The mole fraction of hydrogen in dry air (21 % O2) of a fresh gas with
/// the hydrogen mass fraction `y_f`.
pub fn hydrogen_in_air(y_f: f64) -> f64 {
    let a = y_f / M_H2;
    a / (a + (1.0 - y_f) / M_AIR)
}

/// The molar mass of the air of the ignition delays, 21 % O2 and 79 % N2.
pub const M_AIR: f64 = 0.21 * M_O2 + 0.79 * 28.0134e-3;

/// Mass fractions of the mechanism's species of `x_h2` hydrogen in air.
fn fresh(m: &Mechanism, x_h2: f64) -> Result<Vec<f64>> {
    let mut x = vec![0.0; m.len()];
    for (s, v) in [
        ("H2", x_h2),
        ("O2", 0.21 * (1.0 - x_h2)),
        ("N2", 0.79 * (1.0 - x_h2)),
    ] {
        let i = m.index(s).ok_or_else(|| {
            bad(
                "chemistry.detonation.mechanism",
                format!("the mechanism {} has no species {s}", m.name),
            )
        })?;
        x[i] = v;
    }
    Ok(reactor::mass_of_mole(m, &x))
}

/// The ignition delay of the mixture `y0` at `t0`, `p` (s): the time of the
/// steepest temperature rise of a constant-pressure reactor, `None` when
/// nothing ignites within `limit`.
pub fn ignition_delay(m: &Mechanism, y0: &[f64], t0: f64, p: f64, limit: f64) -> Option<f64> {
    let n = m.len();
    let prog = m.program();
    let mut z = y0.to_vec();
    z.push(t0);
    let mut work = vec![0.0; kc::work_len(n)];
    let set = kc::Settings {
        rtol: 1e-5,
        ..kc::Settings::default()
    };
    // geometric steps in time, 2 % each: the resolution of the delay
    let (mut t, mut h, mut best, mut at) = (1e-9, 0.0, 0.0, None);
    let mut dt = t;
    let mut prev = t0;
    while t <= limit {
        let st = kc::integrate(
            &prog,
            p,
            &mut z,
            dt,
            &kc::Settings { h0: h, ..set },
            &mut work,
        );
        if st.status != 0 {
            return None;
        }
        h = st.h_last;
        let rate = (z[n] - prev) / dt;
        if rate > best && z[n] - t0 > 50.0 {
            best = rate;
            at = Some(t - 0.5 * dt);
        }
        // past the steepest rise
        if z[n] - t0 > 400.0 && rate < 0.2 * best {
            break;
        }
        prev = z[n];
        dt = 0.02 * t;
        t += dt;
    }
    at
}

/// The table of the ignition delays and of the extent of the reaction at
/// equilibrium.
#[derive(Debug, Clone, PartialEq)]
pub struct Induction {
    /// ln t_i, over X_H2, ln p and 1/T.
    ln_t: Vec<f32>,
    /// The share λ_eq of the burnable hydrogen that is water at
    /// equilibrium, over X_H2, ln p and T.
    extent: Vec<f32>,
}

/// The grid of the delays: X_H2 (that of the extent too).
const X: (f64, f64, usize) = (0.08, 0.60, 14);
/// ln p, 0.5 to 150 bar.
const P: (f64, f64, usize) = (10.819_778_284_410_283, 16.523_560_759_066_484, 16);
/// 1/T, 2500 K to 700 K.
const IT: (f64, f64, usize) = (4.0e-4, 1.428_571_428_571_428_6e-3, 41);
/// T of the extent (K).
const TE: (f64, f64, usize) = (1400.0, 4600.0, 33);
/// ln p of the extent, 0.5 to 150 bar.
const PE: (f64, f64, usize) = (P.0, P.1, 9);
/// The longest delay of the table (s): a gas that needs longer does not
/// ignite in a run of milliseconds.
const LIMIT: f64 = 1.0;

/// The table of `konnov-h2`, written by `cargo run --release -p
/// foehncraft-flow --example detonation_table`.
const KONNOV: &str = include_str!("../../data/detonation-konnov-h2.txt");
/// Steps per unit of ln t_i and of λ in the file.
const SCALE: (f64, f64) = (1e3, 1e4);

fn node(g: (f64, f64, usize), i: usize) -> f64 {
    g.0 + (g.1 - g.0) * i as f64 / (g.2 - 1) as f64
}

/// The lower node and the weight of the upper one; held at the ends.
#[inline(always)]
fn place(g: (f64, f64, usize), v: f64) -> (usize, f64) {
    let s = ((v - g.0) / (g.1 - g.0) * (g.2 - 1) as f64).clamp(0.0, (g.2 - 1) as f64);
    let i = (s as usize).min(g.2 - 2);
    (i, s - i as f64)
}

/// ln t_i of the node `k` of the delays.
fn delay_node(m: &Mechanism, k: usize) -> Result<f32> {
    let (i, j, l) = (k / (P.2 * IT.2), k / IT.2 % P.2, k % IT.2);
    let y = fresh(m, node(X, i))?;
    let (p, t) = (node(P, j).exp(), 1.0 / node(IT, l));
    Ok(ignition_delay(m, &y, t, p, LIMIT).unwrap_or(LIMIT).ln() as f32)
}

/// λ_eq of the node `k`: the extent of H2 + ½ O2 → H2O that has the
/// enthalpy of the equilibrium of all species at the same T and p.
fn extent_node(m: &Mechanism, k: usize) -> Result<f32> {
    let (i, j, l) = (k / (PE.2 * TE.2), k / TE.2 % PE.2, k % TE.2);
    let y = fresh(m, node(X, i))?;
    let (p, t) = (node(PE, j).exp(), node(TE, l));
    let h = |y: &[f64]| equilibrium::enthalpy(m, y, t);
    let (h0, h1) = (h(&y), h(&burnt(m, &y, 1.0)?));
    let eq = equilibrium::tp(m, &y, t, p, None)?;
    Ok(((h(&eq.mass_fractions) - h0) / (h1 - h0)).clamp(0.0, 1.0) as f32)
}

impl Induction {
    /// The table of `mechanism`: the one of the program for `konnov-h2`,
    /// else computed (minutes: thousands of reactors, on all threads).
    pub fn of(mechanism: &str, base: Option<&std::path::Path>) -> Result<Self> {
        if mechanism == "konnov-h2" {
            Self::parse(KONNOV)
        } else {
            Self::build(mechanism, base)
        }
    }

    /// Computes the table of `mechanism`.
    pub fn build(mechanism: &str, base: Option<&std::path::Path>) -> Result<Self> {
        let m = Mechanism::load(mechanism, base)?;
        Ok(Self {
            ln_t: (0..X.2 * P.2 * IT.2)
                .into_par_iter()
                .map(|k| delay_node(&m, k))
                .collect::<Result<_>>()?,
            extent: (0..X.2 * PE.2 * TE.2)
                .into_par_iter()
                .map(|k| extent_node(&m, k))
                .collect::<Result<_>>()?,
        })
    }

    /// The table as text: whole numbers, a line per X_H2 and p, first the
    /// delays, then the extents.
    pub fn to_text(&self, mechanism: &str) -> String {
        let mut s = format!(
            "# Ignition delays and equilibrium extents of hydrogen in air ({mechanism}),\n\
             # written by crates/foehncraft-flow/examples/detonation_table.rs.\n\
             # 1000 ln(t_i/s) over 1/T, a line per X_H2 and p; then 10000 lambda_eq over T.\n"
        );
        for (v, n, f) in [(&self.ln_t, IT.2, SCALE.0), (&self.extent, TE.2, SCALE.1)] {
            for row in v.chunks(n) {
                let row: Vec<String> = row
                    .iter()
                    .map(|v| format!("{}", (f64::from(*v) * f).round()))
                    .collect();
                s += &row.join(" ");
                s.push('\n');
            }
        }
        s
    }

    fn parse(text: &str) -> Result<Self> {
        let v = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .flat_map(str::split_whitespace)
            .map(|w| w.parse::<f64>().map_err(anyhow::Error::from))
            .collect::<Result<Vec<_>>>()?;
        let n = X.2 * P.2 * IT.2;
        anyhow::ensure!(
            v.len() == n + X.2 * PE.2 * TE.2,
            "the table of the ignition delays has {} numbers",
            v.len()
        );
        Ok(Self {
            ln_t: v[..n].iter().map(|v| (v / SCALE.0) as f32).collect(),
            extent: v[n..].iter().map(|v| (v / SCALE.1) as f32).collect(),
        })
    }

    /// 1/t_i of fresh gas at `t`, `p` with the hydrogen mole fraction `x`;
    /// 0 for gas that does not ignite (colder than 700 K, or a mixture
    /// outside 4 to 75 % hydrogen).
    #[inline(always)]
    pub fn rate(&self, t: f64, p: f64, x: f64) -> f64 {
        if !(t > 700.0 && x > 0.04 && x < 0.75) {
            return 0.0;
        }
        let at = [place(X, x), place(P, p.ln()), place(IT, 1.0 / t)];
        (-interpolate(&self.ln_t, (P.2, IT.2), at)).exp()
    }

    /// The share of the burnable hydrogen that is water at equilibrium at
    /// `t`, `p` (1 below 1400 K).
    #[inline(always)]
    pub fn extent(&self, t: f64, p: f64, x: f64) -> f64 {
        if t <= TE.0 {
            return 1.0;
        }
        let at = [place(X, x), place(PE, p.ln()), place(TE, t)];
        interpolate(&self.extent, (PE.2, TE.2), at)
    }
}

/// The trilinear value of a table over (X_H2, p, T).
#[inline(always)]
fn interpolate(v: &[f32], (np, nt): (usize, usize), at: [(usize, f64); 3]) -> f64 {
    let [(i, a), (j, b), (l, c)] = at;
    let v = |di: usize, dj: usize, dl: usize| f64::from(v[((i + di) * np + j + dj) * nt + l + dl]);
    let mut s = 0.0;
    for (di, wa) in [(0, 1.0 - a), (1, a)] {
        for (dj, wb) in [(0, 1.0 - b), (1, b)] {
            s += wa * wb * ((1.0 - c) * v(di, dj, 0) + c * v(di, dj, 1));
        }
    }
    s
}

/// The mixture of the fresh gas `y` with the share `extent` of its burnable
/// hydrogen turned to water.
fn burnt(m: &Mechanism, y: &[f64], extent: f64) -> Result<Vec<f64>> {
    let at = |s: &str| m.index(s);
    let (Some(f), Some(o), Some(w)) = (at("H2"), at("O2"), at("H2O")) else {
        return Err(bad("mechanism", "the mechanism has no H2, O2 or H2O"));
    };
    let mut b = y.to_vec();
    let d = extent * y[f].min(y[o] * M_H2 / (0.5 * M_O2));
    b[f] -= d;
    b[o] -= d * 0.5 * M_O2 / M_H2;
    b[w] += d * M_H2O / M_H2;
    Ok(b)
}

/// The state behind a Chapman-Jouguet detonation and at the von Neumann
/// spike.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, schemars::JsonSchema)]
pub struct ChapmanJouguet {
    /// The speed of the wave (m/s).
    pub speed: f64,
    /// The pressure behind it (Pa).
    pub pressure: f64,
    /// The temperature behind it (K).
    pub temperature: f64,
    /// The pressure behind the leading shock, before the reaction (Pa).
    pub spike_pressure: f64,
    /// The temperature there (K).
    pub spike_temperature: f64,
}

/// The state `(p, T)` on the Hugoniot curve at the density ratio
/// `x` = ρ₁/ρ₂: `caloric(T, p)` gives (R, h) of the gas behind the wave.
fn hugoniot(
    (t1, p1, r1, h1): (f64, f64, f64, f64),
    x: f64,
    mut caloric: impl FnMut(f64, f64) -> Result<(f64, f64)>,
) -> Result<(f64, f64)> {
    let v1 = r1 * t1 / p1;
    let (mut p, mut t);
    let (mut lo, mut hi) = (t1, 8000.0);
    loop {
        t = 0.5 * (lo + hi);
        // the pressure of the density: R depends on p weakly, two passes
        p = p1 * t / t1 / x;
        let mut rh = (r1, 0.0);
        for _ in 0..3 {
            rh = caloric(t, p)?;
            p = rh.0 * t / (v1 * x);
        }
        // h₂ − h₁ = ½ (p₂ − p₁)(v₁ + v₂)
        let f = rh.1 - h1 - 0.5 * (p - p1) * v1 * (1.0 + x);
        if f > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        if hi - lo < 1e-6 {
            return Ok((p, t));
        }
    }
}

/// The Chapman-Jouguet detonation of the fresh gas (`t1`, `p1`, R, h, with
/// the enthalpy of formation) into products of `products(T, p)` → (R, h);
/// `frozen(T)` is the enthalpy of the fresh gas for the spike.
pub fn chapman_jouguet(
    (t1, p1, r1): (f64, f64, f64),
    frozen: impl Fn(f64) -> f64,
    mut products: impl FnMut(f64, f64) -> Result<(f64, f64)>,
) -> Result<ChapmanJouguet> {
    let one = (t1, p1, r1, frozen(t1));
    let v1 = r1 * t1 / p1;
    // the wave speed over the density ratio has its minimum at the
    // Chapman-Jouguet point: golden section
    let mut speed = |x: f64| -> Result<f64> {
        let (p, _) = hugoniot(one, x, &mut products)?;
        Ok((v1 * (p - p1) / (1.0 - x)).max(0.0).sqrt())
    };
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut a, mut b) = (0.40, 0.80);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (speed(c)?, speed(d)?);
    while b - a > 1e-6 {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = speed(c)?;
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = speed(d)?;
        }
    }
    let x = 0.5 * (a + b);
    let speed = speed(x)?;
    let (pressure, temperature) = hugoniot(one, x, &mut products)?;
    // the shock of that speed in the unburnt gas: the density ratio at
    // which the frozen Hugoniot meets the Rayleigh line
    let (mut lo, mut hi) = (0.05, 0.9);
    let mut spike = (0.0, 0.0);
    while hi - lo > 1e-9 {
        let x = 0.5 * (lo + hi);
        spike = hugoniot(one, x, |t, _| Ok((r1, frozen(t))))?;
        let s = (v1 * (spike.0 - p1) / (1.0 - x)).max(0.0).sqrt();
        if s > speed {
            lo = x;
        } else {
            hi = x;
        }
    }
    Ok(ChapmanJouguet {
        speed,
        pressure,
        temperature,
        spike_pressure: spike.0,
        spike_temperature: spike.1,
    })
}

/// (R, h(T)) of the mass fractions `y` of `sp`.
fn mixture<'a>(sp: &'a [Species], y: &'a [f64]) -> (f64, impl Fn(f64) -> f64 + 'a) {
    let r = sp.iter().zip(y).map(|(s, y)| y * R / s.molar_mass).sum();
    (r, move |t: f64| {
        sp.iter()
            .zip(y)
            .map(|(s, y)| y * R * t * s.h_over_rt(t) / s.molar_mass)
            .sum()
    })
}

/// The detonation of `x_h2` hydrogen in air at `t1`, `p1` with the
/// products of `table` (what the model of a run burns to) and with the
/// equilibrium of `mechanism`, all its species.
pub fn hydrogen_air(
    (mechanism, table): (&str, &Induction),
    base: Option<&std::path::Path>,
    x_h2: f64,
    t1: f64,
    p1: f64,
) -> Result<(ChapmanJouguet, ChapmanJouguet)> {
    let m = Mechanism::load(mechanism, base)?;
    let y = fresh(&m, x_h2)?;
    let (r1, h1) = mixture(&m.data, &y);
    let model = chapman_jouguet((t1, p1, r1), &h1, |t, p| {
        let b = burnt(&m, &y, table.extent(t, p, x_h2))?;
        let (r, h) = mixture(&m.data, &b);
        Ok((r, h(t)))
    })?;
    let mut warm = Vec::new();
    let full = chapman_jouguet((t1, p1, r1), &h1, |t, p| {
        let s = equilibrium::tp(&m, &y, t, p, Some(&mut warm))?;
        let (r, h) = mixture(&m.data, &s.mass_fractions);
        Ok((r, h(t)))
    })?;
    Ok((model, full))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The wave of the model against the equilibrium of the mechanism, and
    /// that against the published value of stoichiometric hydrogen-air
    /// (1968 m/s and 15.6 bar at 1 atm and 298 K, CEA; Shepherd's
    /// detonation database).
    #[test]
    fn chapman_jouguet_of_hydrogen_air() {
        let tab = Induction::of("konnov-h2", None).unwrap();
        for x in [0.15, 0.2, 0.2958, 0.4] {
            let (m, e) = hydrogen_air(("konnov-h2", &tab), None, x, 298.0, 101_325.0).unwrap();
            eprintln!("{x}: model {m:?}\n   equilibrium {e:?}");
            assert!((m.speed / e.speed - 1.0).abs() < 0.015, "{x}");
            assert!((m.pressure / e.pressure - 1.0).abs() < 0.03, "{x}");
            if x == 0.2958 {
                assert!((e.speed / 1968.0 - 1.0).abs() < 0.01);
                assert!((e.pressure / 15.6e5 - 1.0).abs() < 0.03);
            }
        }
    }

    /// The file of the program is the table of its mechanism: a node in
    /// each part of the grid.
    #[test]
    fn the_table_of_the_program_is_that_of_the_mechanism() {
        let tab = Induction::of("konnov-h2", None).unwrap();
        let m = Mechanism::load("konnov-h2", None).unwrap();
        for k in (0..tab.ln_t.len()).step_by(977) {
            let v = delay_node(&m, k).unwrap();
            assert!((tab.ln_t[k] - v).abs() < 2e-3, "{k}: {} {v}", tab.ln_t[k]);
        }
        for k in (0..tab.extent.len()).step_by(101) {
            let v = extent_node(&m, k).unwrap();
            assert!(
                (tab.extent[k] - v).abs() < 2e-4,
                "{k}: {} {v}",
                tab.extent[k]
            );
        }
        // the slow side of the explosion limits and the shock of a
        // detonation
        assert!(1.0 / tab.rate(800.0, 1e6, 0.2958) > 1e-2);
        assert!(1.0 / tab.rate(1540.0, 2.8e6, 0.2958) < 1e-6);
        assert_eq!(tab.rate(600.0, 1e6, 0.3), 0.0);
    }
}
