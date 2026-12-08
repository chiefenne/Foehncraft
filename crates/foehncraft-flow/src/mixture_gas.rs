//! The ideal gas of the all-speed form per cell and boundary face (step 33,
//! stage AS7): the gas of the `[fluid]` with its c_p(T) and R/M, or a
//! species mixture of the furnace stage SF1 with the composition of each
//! cell.
//!
//! A mixture of N species with the mass fractions Y_i (the closure species
//! last, [`crate::species`]) has
//!
//! ```text
//! R/M = R Σ Y_i/M_i,   c_p(T, Y) = Σ Y_i c_p,i(T),   h_s(T, Y) = Σ Y_i h_s,i(T),
//! γ = c_p/(c_p − R/M),  c² = γ (R/M) T
//! ```
//!
//! with c_p,i and h_s,i from the NASA-7 polynomials of the species data,
//! h_s counted from [`crate::energy::H_REF_T`] as the h-form of the energy
//! equation of a mixture counts it (D150 for mixtures). So the ratio of the
//! specific heats and the speed of sound follow the temperature and the
//! composition of every cell: hydrogen at 300 K has γ = 1.41 and
//! c = 1 320 m/s, its burnt mixture with air at 2 400 K γ ≈ 1.24. The
//! density ρ = p M/(R T) is that of [`crate::density::Variable`] (the molar
//! factor M/M_fluid of SF1 times the pressure factor of AS1), with the same
//! molar mass: mass fractions below zero count as zero and a condensed
//! species (the liquid of a fog) has no part in it, as in
//! [`foehncraft_kernels::species::mixture`].

use crate::density::Variable;
use crate::energy::{Enthalpy, H_REF_T};
use foehncraft_kernels::species::{R, Species};

/// Mass fractions per species (the closure species last) per cell.
pub(crate) type Fractions = Vec<Vec<f64>>;

/// The gas of the all-speed form: one gas, or a species mixture.
#[derive(Clone, Copy)]
pub(crate) struct Gas<'a> {
    den: &'a Variable,
    h: &'a Enthalpy,
    mix: Option<Mix<'a>>,
}

/// The composition of a species mixture.
#[derive(Clone, Copy)]
struct Mix<'a> {
    sp: &'a [Species],
    /// Y per species per cell (own and halo cells) and per boundary face.
    y: &'a [Vec<f64>],
    yb: &'a [Vec<f64>],
    /// Y per species per own cell at the old levels n and n − 1 of a time
    /// step.
    old: Option<&'a [Fractions; 2]>,
}

/// R/M of the mass fractions `y` at index `i` (J/(kg K)).
fn gas_constant(sp: &[Species], y: &[Vec<f64>], i: usize) -> f64 {
    let mut inv_m = 0.0;
    for (s, y) in sp.iter().zip(y) {
        if !s.is_condensed() {
            inv_m += y[i].max(0.0) / s.molar_mass;
        }
    }
    R * inv_m
}

/// c_p of the mass fractions `y` at index `i` and the temperature `t`.
fn specific_heat(sp: &[Species], y: &[Vec<f64>], i: usize, t: f64) -> f64 {
    sp.iter().zip(y).map(|(s, y)| y[i].max(0.0) * s.cp(t)).sum()
}

/// h_s of the mass fractions `y` at index `i` and the temperature `t`
/// (the fractions as they are, as the h-form of the energy equation takes
/// them).
fn sensible(sp: &[Species], y: &[Vec<f64>], i: usize, t: f64) -> f64 {
    sp.iter()
        .zip(y)
        .map(|(s, y)| y[i] * crate::scalar::species_sensible(s, t))
        .sum()
}

/// γ = c_p/(c_p − R/M), 1 where it is not a number above 1.
fn ratio(cp: f64, r: f64) -> f64 {
    let g = cp / (cp - r);
    if g.is_finite() && g > 1.0 { g } else { 1.0 }
}

/// s°/R of one species at `t` relative to [`H_REF_T`]: ∫ c_p/(R T) dT of
/// its NASA-7 polynomial, with c_p held at the edge of the data range
/// outside it (as [`Species::h_over_rt`] holds it).
fn entropy_over_r(s: &Species, t: f64) -> f64 {
    let at = |t: f64| {
        let te = t.max(s.t_range[0]).min(s.t_range[2]);
        let a = if te <= s.t_range[1] { &s.low } else { &s.high };
        let inside =
            a[0] * te.ln() + te * (a[1] + te * (a[2] / 2.0 + te * (a[3] / 3.0 + te * a[4] / 4.0)))
                + a[6];
        inside + s.cp_over_r(te) * (t / te).ln()
    };
    at(t) - at(H_REF_T)
}

impl<'a> Gas<'a> {
    /// The gas of the density `den` with h_s(T) `h` of the `[fluid]`, or
    /// the mixture of the species `link` (with the fractions of the old
    /// levels `old` in a time step).
    pub(crate) fn new(
        den: &'a Variable,
        h: &'a Enthalpy,
        link: Option<&'a crate::species::Link>,
        old: Option<&'a [Fractions; 2]>,
    ) -> Self {
        let mix = link.filter(|l| !l.y_cell.is_empty()).map(|l| Mix {
            sp: &l.res.data,
            y: &l.y_cell,
            yb: &l.y_bface,
            old,
        });
        Self { den, h, mix }
    }

    /// True for a species mixture.
    pub(crate) fn is_mixture(&self) -> bool {
        self.mix.is_some()
    }

    /// R/M of cell `c` (J/(kg K); NaN for a liquid).
    pub(crate) fn r(&self, c: usize) -> f64 {
        match &self.mix {
            Some(m) => gas_constant(m.sp, m.y, c),
            None => self.den.gas_constant().unwrap_or(f64::NAN),
        }
    }

    /// R/M of boundary face `fb`.
    pub(crate) fn r_face(&self, fb: usize) -> f64 {
        match &self.mix {
            Some(m) => gas_constant(m.sp, m.yb, fb),
            None => self.den.gas_constant().unwrap_or(f64::NAN),
        }
    }

    /// c_p of cell `c` at `t` (J/(kg K)).
    pub(crate) fn cp(&self, c: usize, t: f64) -> f64 {
        match &self.mix {
            Some(m) => specific_heat(m.sp, m.y, c, t),
            None => self.den.specific_heat().at(t),
        }
    }

    /// c_p of boundary face `fb` at `t`.
    pub(crate) fn cp_face(&self, fb: usize, t: f64) -> f64 {
        match &self.mix {
            Some(m) => specific_heat(m.sp, m.yb, fb, t),
            None => self.den.specific_heat().at(t),
        }
    }

    /// γ = c_p/c_v of cell `c` at `t` (1 for a liquid).
    pub(crate) fn gamma(&self, c: usize, t: f64) -> f64 {
        match &self.mix {
            Some(_) => ratio(self.cp(c, t), self.r(c)),
            None => self.den.gamma(t),
        }
    }

    /// γ of boundary face `fb` at `t`.
    pub(crate) fn gamma_face(&self, fb: usize, t: f64) -> f64 {
        match &self.mix {
            Some(_) => ratio(self.cp_face(fb, t), self.r_face(fb)),
            None => self.den.gamma(t),
        }
    }

    /// h_s of cell `c` at `t` (J/kg, from [`H_REF_T`]).
    pub(crate) fn h(&self, c: usize, t: f64) -> f64 {
        match &self.mix {
            Some(m) => sensible(m.sp, m.y, c, t),
            None => self.h.at(t),
        }
    }

    /// h_s of own cell `c` at `t` with the composition of the old level
    /// `i` (0: level n, 1: level n − 1); the current composition without
    /// old levels.
    pub(crate) fn h_old(&self, i: usize, c: usize, t: f64) -> f64 {
        match &self.mix {
            Some(m) => match m.old {
                Some(o) => sensible(m.sp, &o[i.min(1)], c, t),
                None => sensible(m.sp, m.y, c, t),
            },
            None => self.h.at(t),
        }
    }

    /// The specific entropy of cell `c` (J/(kg K)) at `t` and the absolute
    /// pressure `p`, relative to [`H_REF_T`] and the pressure `p_ref`: of
    /// one gas ∫ c_p/T dT − (R/M) ln(p/p_ref); of a mixture
    /// Σ Y_i (s_i(T) − R_i ln(X_i p/p_ref)), with the entropy of mixing
    /// (a species with X_i = 0 has no part).
    pub(crate) fn entropy(&self, c: usize, t: f64, p: f64, p_ref: f64) -> f64 {
        let Some(m) = &self.mix else {
            let r = self.den.gas_constant().unwrap_or(f64::NAN);
            return crate::real_gas::entropy_t(self.den.specific_heat(), t) - r * (p / p_ref).ln();
        };
        let r_mix = gas_constant(m.sp, m.y, c);
        let mut s = 0.0;
        for (sp, y) in m.sp.iter().zip(m.y) {
            let yi = y[c].max(0.0);
            if yi == 0.0 {
                continue;
            }
            let ri = R / sp.molar_mass;
            s += yi * ri * entropy_over_r(sp, t);
            if !sp.is_condensed() {
                // X_i = Y_i (R_i/R_mix)
                s -= yi * ri * (yi * ri / r_mix * p / p_ref).ln();
            }
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(name: &str) -> Species {
        crate::species::database()[name].kernel()
    }

    #[test]
    fn entropy_integrates_the_specific_heat() {
        // d(s/R)/dT = c_p/(R T) for a species of two ranges, also across
        // the middle temperature and outside the data range
        for name in ["H2", "N2", "H2O", "O2"] {
            let s = data(name);
            for t in [250.0, 300.0, 990.0, 1010.0, 2500.0, 3600.0] {
                let dt = 1e-4 * t;
                let slope = (entropy_over_r(&s, t + dt) - entropy_over_r(&s, t - dt)) / (2.0 * dt);
                let exact = s.cp_over_r(t) / t;
                assert!(
                    ((slope - exact) / exact).abs() < 1e-5,
                    "{name} at {t} K: {slope} against {exact}"
                );
            }
            // the two ranges meet at 1000 K (the data's rounding leaves a
            // jump of up to 2e-6 in s/R, about 1e-7 of its value)
            let jump = entropy_over_r(&s, 1000.0 + 1e-9) - entropy_over_r(&s, 1000.0 - 1e-9);
            assert!(jump.abs() < 1e-5, "{name}: jump {jump} at 1000 K");
            assert_eq!(entropy_over_r(&s, H_REF_T), 0.0);
        }
    }

    #[test]
    fn hydrogen_and_air_have_their_own_gamma() {
        // the mixture of one species is that species: γ of H2 at 300 K is
        // 1.405 (c_p 14.31 kJ/(kg K), R/M 4124 J/(kg K)), its speed of
        // sound 1 320 m/s; air (O2 0.233, N2 0.767) 1.400 and 347 m/s
        let sp = [data("H2"), data("O2"), data("N2")];
        let y = vec![vec![1.0, 0.0], vec![0.0, 0.2329], vec![0.0, 0.7671]];
        let (cp, r) = (specific_heat(&sp, &y, 0, 300.0), gas_constant(&sp, &y, 0));
        let g = ratio(cp, r);
        assert!((g - 1.405).abs() < 2e-3, "γ of H2 {g}");
        assert!(((g * r * 300.0).sqrt() - 1320.0).abs() < 5.0);
        let (cp, r) = (specific_heat(&sp, &y, 1, 300.0), gas_constant(&sp, &y, 1));
        let g = ratio(cp, r);
        assert!((g - 1.400).abs() < 2e-3, "γ of air {g}");
        assert!(((g * r * 300.0).sqrt() - 347.2).abs() < 1.0);
    }
}
