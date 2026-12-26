//! The gas of the explicit path: a mixture of at most [`MAX_SPECIES`]
//! ideal gases with tabulated enthalpies.
//!
//! The specific internal energy e_k(T) = h_k(T) − R_k T of each species
//! (the enthalpy of formation included) is taken from its polynomials at
//! the nodes of a table with the spacing [`DT`] and runs straight between
//! them. The energy of a mixture is then piecewise linear in T, and the
//! temperature of a given energy follows exactly, without an iteration
//! tolerance: a cell keeps its total energy to round-off.

use foehncraft_kernels::species::{R, Species};

/// The largest number of species of the explicit path.
pub const MAX_SPECIES: usize = 4;
/// The spacing of the energy table (K).
pub const DT: f64 = 5.0;
/// The lowest temperature of the table (K).
pub const T_MIN: f64 = 50.0;
/// The highest temperature of the table (K).
pub const T_MAX: f64 = 8000.0;

/// Mass fractions.
pub type Fractions = [f64; MAX_SPECIES];

/// The thermodynamics of the species of a run.
#[derive(Debug, Clone)]
pub struct Gas {
    /// Number of species.
    pub n: usize,
    /// R/M_k (J/(kg K)); zero for the unused ones.
    pub r: Fractions,
    /// Molar masses (kg/mol).
    pub molar_mass: Fractions,
    /// e_k at the nodes T_MIN + i DT (J/kg).
    e: Vec<Fractions>,
}

impl Gas {
    /// The mixture of `species`.
    pub fn new(species: &[Species]) -> Self {
        assert!(
            (1..=MAX_SPECIES).contains(&species.len()),
            "one to {MAX_SPECIES} species"
        );
        let mut r = [0.0; MAX_SPECIES];
        let mut molar_mass = [1.0; MAX_SPECIES];
        for (k, s) in species.iter().enumerate() {
            r[k] = R / s.molar_mass;
            molar_mass[k] = s.molar_mass;
        }
        let e = Self::table(|k, t| {
            species
                .get(k)
                .map_or(0.0, |s| r[k] * t * (s.h_over_rt(t) - 1.0))
        });
        Self {
            n: species.len(),
            r,
            molar_mass,
            e,
        }
    }

    /// One gas with the constant heat capacity `cp` (J/(kg K)) and the gas
    /// constant `rgas` (J/(kg K)), e = 0 at 0 K.
    pub fn constant(cp: f64, rgas: f64) -> Self {
        let mut r = [0.0; MAX_SPECIES];
        r[0] = rgas;
        let mut molar_mass = [1.0; MAX_SPECIES];
        molar_mass[0] = R / rgas;
        Self {
            n: 1,
            r,
            molar_mass,
            e: Self::table(|k, t| if k == 0 { (cp - rgas) * t } else { 0.0 }),
        }
    }

    fn table(e: impl Fn(usize, f64) -> f64) -> Vec<Fractions> {
        let n = ((T_MAX - T_MIN) / DT).round() as usize + 1;
        (0..n)
            .map(|i| {
                let t = T_MIN + DT * i as f64;
                std::array::from_fn(|k| e(k, t))
            })
            .collect()
    }

    /// The gas constant of a mixture (J/(kg K)).
    #[inline(always)]
    pub fn rgas(&self, y: &Fractions) -> f64 {
        y[0] * self.r[0] + y[1] * self.r[1] + y[2] * self.r[2] + y[3] * self.r[3]
    }

    #[inline(always)]
    fn node(&self, i: usize, y: &Fractions) -> f64 {
        let e = &self.e[i];
        y[0] * e[0] + y[1] * e[1] + y[2] * e[2] + y[3] * e[3]
    }

    #[inline(always)]
    fn interval(&self, t: f64) -> usize {
        // a NaN lands in the first interval
        let i = ((t - T_MIN) / DT) as usize;
        i.min(self.e.len() - 2)
    }

    /// e(T) of a mixture (J/kg).
    #[inline(always)]
    pub fn energy(&self, y: &Fractions, t: f64) -> f64 {
        let i = self.interval(t);
        let (a, b) = (self.node(i, y), self.node(i + 1, y));
        a + (b - a) * (t - (T_MIN + DT * i as f64)) / DT
    }

    /// The temperature at which the mixture has the energy `e`, and its
    /// c_v there; `guess` starts the search.
    #[inline(always)]
    pub fn temperature(&self, y: &Fractions, e: f64, guess: f64) -> (f64, f64) {
        self.solve(y, e, 0.0, guess)
    }

    /// The temperature at which the mixture has the enthalpy `h`.
    #[inline(always)]
    pub fn temperature_of_enthalpy(&self, y: &Fractions, h: f64, guess: f64) -> f64 {
        self.solve(y, h, self.rgas(y), guess).0
    }

    /// The temperature of e(T) + r T = `target`, and the slope there.
    #[inline(always)]
    fn solve(&self, y: &Fractions, target: f64, r: f64, guess: f64) -> (f64, f64) {
        let last = self.e.len() - 2;
        let mut i = self.interval(guess);
        let mut t = guess;
        let mut slope = 0.0;
        // each pass solves the line of one interval; the energy is convex
        // enough that a few passes find the interval that holds the value
        for _ in 0..64 {
            let t0 = T_MIN + DT * i as f64;
            let (a, b) = (self.node(i, y), self.node(i + 1, y));
            slope = (b - a) / DT + r;
            t = t0 + (target - a - r * t0) / slope;
            let j = self.interval(t);
            if j == i || !t.is_finite() {
                break;
            }
            // next to it and just at the edge: round-off decides, take it
            if (t < t0 && t0 - t < 1e-9 * t0) || (i == last && t > t0) || (i == 0 && t < t0) {
                break;
            }
            i = j;
        }
        (t, slope)
    }

    /// c² of the frozen sound speed at `t` with `cv` of the mixture.
    #[inline(always)]
    pub fn sound2(&self, rgas: f64, cv: f64, t: f64) -> f64 {
        (1.0 + rgas / cv) * rgas * t
    }

    /// The specific heat c_v of a mixture at `t` (J/(kg K)).
    #[inline(always)]
    pub fn cv(&self, y: &Fractions, t: f64) -> f64 {
        let i = self.interval(t);
        (self.node(i + 1, y) - self.node(i, y)) / DT
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_energy_of_a_temperature_gives_it_back() {
        let db = crate::species::database();
        let sp: Vec<Species> = ["H2", "O2", "H2O", "N2"]
            .iter()
            .map(|s| db[*s].kernel())
            .collect();
        let g = Gas::new(&sp);
        let y = [0.02, 0.2, 0.05, 0.73];
        for t in [60.0, 250.0, 300.0, 999.9, 1000.0, 1003.0, 2950.0, 5000.0] {
            let e = g.energy(&y, t);
            for guess in [100.0, 300.0, 4000.0] {
                let (back, cv) = g.temperature(&y, e, guess);
                assert!((back - t).abs() < 1e-8 * t, "{t} from {guess}: {back}");
                assert!(cv > 600.0 && cv < 3000.0);
            }
            // the table against the polynomials
            let exact: f64 = (0..4)
                .map(|k| y[k] * g.r[k] * t * (sp[k].h_over_rt(t) - 1.0))
                .sum();
            assert!((e - exact).abs() < 2.0, "{t}: {e} {exact}");
        }
        let c = Gas::constant(1005.0, 287.0);
        let (t, cv) = c.temperature(&[1.0, 0.0, 0.0, 0.0], 718.0 * 432.1, 300.0);
        assert!((t - 432.1).abs() < 1e-9 && (cv - 718.0).abs() < 1e-9);
    }
}
