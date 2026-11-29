//! Weighted sum of grey gases for H₂O–CO₂ mixtures (step 29, R1f; RA2 of
//! the advanced radiation path).
//!
//! The total emissivity of a path s through a mixture at temperature T,
//! molar ratio M_r = x_H₂O/x_CO₂ and partial pressure p_a = (x_H₂O + x_CO₂) p
//! is a sum over grey gases with a transparent window (gas 0):
//!
//!   ε(T, s) = Σ_{j=1..J} a_j(T) (1 − exp(−K_j p_a s)),   a_0 = 1 − Σ_{j≥1} a_j,
//!
//! with the pressure absorption coefficients K_j (1/(atm m)) and the weights
//! a_j polynomials in T/T_ref. A published set gives both with coefficients
//! that depend on M_r ([`Form::Ratio`]); an own table (from the line-by-line
//! tool of RA3, or from a paper the user types in) gives them at one
//! composition ([`Form::Table`]).
//!
//! **In Monte Carlo** each grey gas is one grey problem: the cells emit
//! `4 a_j(T) κ_j σT⁴V` and absorb with κ_j = K_j p_a, a grey wall emits
//! `a_j(T_w) ε σT_w⁴A` and absorbs ε of what reaches it, and the sum over the
//! gases is the WSGG solution. A call shares the bundles out among the gases
//! by their emitted power, which is the estimator "one grey gas sampled per
//! bundle with the probability of its power" stratified over the gases (the
//! same expectation, a smaller variance). Each gas is one call of the grey
//! kernel with the effective temperature `a_j^{1/4} T` of every emitter, so
//! the transport, the ranks and the GPU path are those of the grey gas, and
//! every gas closes its own account to the quantum.

use crate::exact::expint;
use crate::solve::{Domain, Settings, Wall};
use anyhow::{Result, bail};
use foehncraft_kernels::radiation::WallKind;

/// The tallies of one WSGG call summed over the grey gases (W, W/m²; the
/// errors in quadrature).
#[derive(Debug, Clone, PartialEq)]
pub struct Sum {
    /// Absorbed power per own cell (W).
    pub absorbed: Vec<f64>,
    /// Emitted power per own cell (W, Monte Carlo quanta).
    pub emitted: Vec<f64>,
    /// Standard error of the net source per cell (W/m³).
    pub source_error: Vec<f64>,
    /// Absorbed power per boundary face (W).
    pub wall_absorbed: Vec<f64>,
    /// Emitted power per boundary face (W).
    pub wall_emitted: Vec<f64>,
    /// Incident flux per boundary face (W/m²; on an open boundary the flux
    /// that leaves).
    pub wall_incident: Vec<f64>,
    /// Standard error of the net wall flux (W/m²).
    pub wall_net_error: Vec<f64>,
    /// Power that escapes through open boundaries (W).
    pub escaped: f64,
    /// Bundles of all gases.
    pub bundles: i64,
    /// Whether the account of every gas closed to its quantum.
    pub closed: bool,
}

/// One atmosphere (Pa).
pub const ATM: f64 = 101_325.0;

/// The composition the coefficients need.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mixture {
    /// Mole fraction of H₂O.
    pub x_h2o: f64,
    /// Mole fraction of CO₂.
    pub x_co2: f64,
    /// Total pressure (Pa).
    pub pressure: f64,
}

impl Mixture {
    /// Molar ratio x_H₂O / x_CO₂ (infinite without CO₂).
    pub fn ratio(&self) -> f64 {
        if self.x_co2 > 0.0 {
            self.x_h2o / self.x_co2
        } else {
            f64::INFINITY
        }
    }

    /// Partial pressure of the absorbing gases (atm).
    pub fn partial_pressure(&self) -> f64 {
        (self.x_h2o + self.x_co2) * self.pressure / ATM
    }
}

/// The form of a set of coefficients.
#[derive(Debug, Clone, PartialEq)]
pub enum Form {
    /// Coefficients that depend on the molar ratio:
    /// K_j = Σ_i d_ji M_r^i and a_j = Σ_i b_ji (T/T_ref)^i with
    /// b_ji = Σ_k c_jik M_r^k.
    Ratio {
        /// Reference temperature (K).
        t_ref: f64,
        /// d_ji: per grey gas the polynomial of K_j in M_r.
        d: Vec<Vec<f64>>,
        /// c_jik: per grey gas and power of T/T_ref the polynomial in M_r.
        c: Vec<Vec<Vec<f64>>>,
    },
    /// Coefficients at one composition: K_j (1/(atm m)) and
    /// a_j = Σ_i b_ji (T/T_ref)^i.
    Table {
        /// Reference temperature (K).
        t_ref: f64,
        /// K_j per grey gas (1/(atm m)).
        k: Vec<f64>,
        /// b_ji per grey gas.
        b: Vec<Vec<f64>>,
    },
}

/// One set of WSGG coefficients with its source and its range.
#[derive(Debug, Clone, PartialEq)]
pub struct Model {
    /// The name of `[radiation.gas] coefficients`.
    pub name: String,
    /// Where the coefficients come from (authors, year, journal, volume,
    /// pages, table), for the run record.
    pub source: String,
    /// The temperatures of the fit (K); the weights are evaluated with T
    /// clamped into this range.
    pub temperature: (f64, f64),
    /// The molar ratios of the fit; M_r is clamped into this range (a
    /// [`Form::Table`] holds at its own composition only).
    pub ratio: (f64, f64),
    /// The coefficients.
    pub form: Form,
}

/// Σ_i p_i x^i.
fn poly(p: &[f64], x: f64) -> f64 {
    p.iter().rev().fold(0.0, |acc, &c| acc * x + c)
}

impl Model {
    /// An own table at one composition.
    pub fn table(
        t_ref: f64,
        k: Vec<f64>,
        b: Vec<Vec<f64>>,
        temperature: (f64, f64),
    ) -> Result<Self> {
        let m = Self {
            name: "table".into(),
            source: "own table of the case file".into(),
            temperature,
            ratio: (0.0, f64::INFINITY),
            form: Form::Table { t_ref, k, b },
        };
        m.check()?;
        Ok(m)
    }

    /// The set checks: one row of weights per grey gas, K_j > 0, a range.
    pub fn check(&self) -> Result<()> {
        let (lo, hi) = self.temperature;
        if !(lo > 0.0 && hi > lo && hi.is_finite()) {
            bail!("WSGG `{}`: temperature range {lo} to {hi} K", self.name);
        }
        let (j, rows, t_ref) = match &self.form {
            Form::Ratio { t_ref, d, c } => (d.len(), c.len(), *t_ref),
            Form::Table { t_ref, k, b } => {
                if k.iter().any(|&x| !(x > 0.0 && x.is_finite())) {
                    bail!("WSGG `{}`: every K_j is > 0 (given {k:?})", self.name);
                }
                (k.len(), b.len(), *t_ref)
            }
        };
        if j == 0 || j != rows {
            bail!(
                "WSGG `{}`: {j} absorption coefficients and {rows} rows of weights; one row per \
                 grey gas",
                self.name
            );
        }
        if !(t_ref > 0.0 && t_ref.is_finite()) {
            bail!("WSGG `{}`: reference temperature {t_ref} K", self.name);
        }
        Ok(())
    }

    /// Grey gases without the window.
    pub fn gases(&self) -> usize {
        match &self.form {
            Form::Ratio { d, .. } => d.len(),
            Form::Table { k, .. } => k.len(),
        }
    }

    fn mr(&self, m: &Mixture) -> f64 {
        m.ratio().clamp(self.ratio.0, self.ratio.1)
    }

    /// The pressure absorption coefficients K_j (1/(atm m)) of the grey
    /// gases 1..J.
    pub fn pressure_absorption(&self, m: &Mixture) -> Vec<f64> {
        match &self.form {
            Form::Ratio { d, .. } => {
                let mr = self.mr(m);
                d.iter().map(|row| poly(row, mr)).collect()
            }
            Form::Table { k, .. } => k.clone(),
        }
    }

    /// The absorption coefficients κ_j = K_j p_a (1/m) of the grey gases
    /// 1..J; the window (gas 0) is transparent.
    pub fn absorption(&self, m: &Mixture) -> Vec<f64> {
        let pa = m.partial_pressure();
        self.pressure_absorption(m)
            .into_iter()
            .map(|k| k * pa)
            .collect()
    }

    /// The weights a_0..a_J at temperature `t` (K): a_j ≥ 0 for the grey
    /// gases and the window a_0 = 1 − Σ a_j, also ≥ 0 (the grey weights are
    /// scaled to a sum of one where a fit gives more).
    pub fn weights(&self, m: &Mixture, t: f64) -> Vec<f64> {
        let x = t.clamp(self.temperature.0, self.temperature.1);
        let mut a = vec![0.0];
        match &self.form {
            Form::Ratio { t_ref, c, .. } => {
                let mr = self.mr(m);
                for cj in c {
                    let b: Vec<f64> = cj.iter().map(|ck| poly(ck, mr)).collect();
                    a.push(poly(&b, x / t_ref).max(0.0));
                }
            }
            Form::Table { t_ref, b, .. } => {
                for bj in b {
                    a.push(poly(bj, x / t_ref).max(0.0));
                }
            }
        }
        let sum: f64 = a[1..].iter().sum();
        if sum > 1.0 {
            a[1..].iter_mut().for_each(|x| *x /= sum);
        } else {
            a[0] = 1.0 - sum;
        }
        a
    }

    /// Total emissivity of an isothermal path `s` (m).
    pub fn emissivity(&self, m: &Mixture, t: f64, s: f64) -> f64 {
        let a = self.weights(m, t);
        self.absorption(m)
            .iter()
            .zip(&a[1..])
            .map(|(k, a)| a * (1.0 - (-k * s).exp()))
            .sum()
    }

    /// The Planck-mean absorption coefficient Σ a_j κ_j (1/m): the gas
    /// emits 4 Σ a_j κ_j σT⁴ per volume.
    pub fn planck_mean(&self, m: &Mixture, t: f64) -> f64 {
        let a = self.weights(m, t);
        self.absorption(m)
            .iter()
            .zip(&a[1..])
            .map(|(k, a)| a * k)
            .sum()
    }

    /// Exact flux leaving each face of an isothermal slab of thickness `l`
    /// (m) between cold black plates, over σT⁴: Σ a_j (1 − 2E₃(κ_j l)).
    pub fn slab_wall_flux(&self, m: &Mixture, t: f64, l: f64) -> f64 {
        let a = self.weights(m, t);
        self.absorption(m)
            .iter()
            .zip(&a[1..])
            .map(|(k, a)| a * (1.0 - 2.0 * expint(3, k * l)))
            .sum()
    }
}

impl Model {
    /// One WSGG call on `dom`: cells at temperatures `t` (K) of the mixture
    /// `m`, boundary faces `walls` (a grey or black wall at its own
    /// temperature); see [`solve_grey_sum`].
    pub fn solve(
        &self,
        dom: &Domain,
        m: &Mixture,
        t: &[f64],
        walls: &[Wall],
        s: &Settings,
    ) -> Result<Sum> {
        let kappa = self.absorption(m);
        let nc = t.len();
        let a_cell: Vec<Vec<f64>> = t.iter().map(|&x| self.weights(m, x)).collect();
        let a_face: Vec<Vec<f64>> = walls
            .iter()
            .map(|w| self.weights(m, w.temperature))
            .collect();
        let gases: Vec<GreyGas> = (0..=kappa.len())
            .map(|j| GreyGas {
                kappa: vec![if j == 0 { 0.0 } else { kappa[j - 1] }; nc],
                cell_weight: a_cell.iter().map(|a| a[j]).collect(),
                face_weight: a_face.iter().map(|a| a[j]).collect(),
            })
            .collect();
        solve_grey_sum(dom, t, walls, &gases, s)
    }
}

/// One grey gas of a sum of grey gases (WSGG, and the FSCK and SLW
/// quadrature points of RA4): its absorption coefficient per cell and its
/// emission weight per cell and per boundary face (a_j at the local
/// temperature; the weights of all gases sum to one at every emitter).
#[derive(Debug, Clone, PartialEq)]
pub struct GreyGas {
    /// κ_j per own cell (1/m).
    pub kappa: Vec<f64>,
    /// a_j per own cell.
    pub cell_weight: Vec<f64>,
    /// a_j per boundary face (used on grey walls only).
    pub face_weight: Vec<f64>,
}

/// A call of a sum of grey gases on `dom`: cells at `t` (K), boundary
/// faces `walls`. Each gas j is one grey call with its κ_j and every
/// emitter at the effective temperature a_j^¼ T (so it emits a_j of its
/// black or grey power), keyed as call `s.call · J + j` for J gases; the
/// bundles of `s` are shared out by the power of the gases (summed exactly
/// over the ranks).
pub fn solve_grey_sum(
    dom: &Domain,
    t: &[f64],
    walls: &[Wall],
    gases: &[GreyGas],
    s: &Settings,
) -> Result<Sum> {
    let n = gases.len();
    let (nc, nf) = (t.len(), walls.len());
    for g in gases {
        anyhow::ensure!(
            g.kappa.len() == nc && g.cell_weight.len() == nc && g.face_weight.len() == nf,
            "a grey gas has one κ and one weight per cell and one weight per face"
        );
    }
    let gas = |j: usize| -> (Vec<f64>, &[f64], Vec<Wall>) {
        let g = &gases[j];
        let teff = (0..nc)
            .map(|c| g.cell_weight[c].powf(0.25) * t[c])
            .collect();
        let w = (0..nf)
            .map(|f| {
                let mut w = walls[f];
                if w.kind == WallKind::Grey {
                    w.temperature *= g.face_weight[f].powf(0.25);
                }
                w
            })
            .collect();
        (teff, &g.kappa, w)
    };
    let gases = n;
    let power: Vec<f64> = (0..gases)
        .map(|j| {
            let (teff, kj, w) = gas(j);
            dom.emitted_power(&teff, kj, &w)
        })
        .collect();
    let total: f64 = power.iter().sum();
    let mut out = Sum {
        absorbed: vec![0.0; nc],
        emitted: vec![0.0; nc],
        source_error: vec![0.0; nc],
        wall_absorbed: vec![0.0; nf],
        wall_emitted: vec![0.0; nf],
        wall_incident: vec![0.0; nf],
        wall_net_error: vec![0.0; nf],
        escaped: 0.0,
        bundles: 0,
        closed: true,
    };
    for (j, &p) in power.iter().enumerate() {
        if p.is_nan() || p <= 0.0 {
            continue;
        }
        let (teff, kj, w) = gas(j);
        let sj = Settings {
            bundles: ((s.bundles as f64 * p / total).round() as u64).max(1),
            call: s.call * gases as u64 + j as u64,
            ..*s
        };
        let sol = dom.solve_faces(&teff, kj, &w, &sj)?;
        let q = sol.quantum;
        for c in 0..nc {
            out.absorbed[c] += sol.absorbed[c] as f64 * q;
            out.emitted[c] += sol.emitted[c] as f64 * q;
            out.source_error[c] += sol.source_error[c].powi(2);
        }
        for f in 0..nf {
            out.wall_absorbed[f] += sol.wall_absorbed[f] as f64 * q;
            out.wall_emitted[f] += sol.wall_emitted[f] as f64 * q;
            out.wall_incident[f] += sol.wall_incident[f];
            out.wall_net_error[f] += sol.wall_net_error[f].powi(2);
        }
        out.escaped += sol.ledger.escaped as f64 * q;
        out.bundles += sol.bundles;
        out.closed &= sol.ledger.closes();
    }
    out.source_error.iter_mut().for_each(|e| *e = e.sqrt());
    out.wall_net_error.iter_mut().for_each(|e| *e = e.sqrt());
    Ok(out)
}

/// Bordbar, Węcel & Hyppänen (2014), Table 1: d_ik (K_i = Σ_k d_ik M_r^k).
const BORDBAR_2014_D: [[f64; 5]; 4] = [
    [0.0340429, 0.0652305, -0.0463685, 0.0138684, -0.001445],
    [0.3509457, 0.7465138, -0.529309, 0.1594423, -0.0166326],
    [4.57074, 2.168067, -1.498901, 0.4917165, -0.0542999],
    [109.8169, -50.92359, 23.43236, -5.163892, 0.4393889],
];
/// Bordbar, Węcel & Hyppänen (2014), Table 1: c_ijk (b_ij = Σ_k c_ijk M_r^k),
/// gas i, power j of T/T_ref.
const BORDBAR_2014_C: [[[f64; 5]; 5]; 4] = [
    [
        [0.7412956, -0.5244441, 0.582286, -0.2096994, 0.0242031],
        [-0.9412652, 0.2799577, -0.7672319, 0.3204027, -0.0391017],
        [0.8531866, 0.0823075, 0.528943, -0.2468463, 0.031094],
        [-0.3342806, 0.1474987, -0.4160689, 0.1697627, -0.0204066],
        [0.0431436, -0.0688622, 0.1109773, -0.0420861, 0.0049188],
    ],
    [
        [0.1552073, -0.4862117, 0.3668088, -0.1055508, 0.0105857],
        [0.6755648, 1.409271, -1.383449, 0.457521, -0.0501976],
        [-1.125394, -0.5913199, 0.9085441, -0.3334201, 0.0384236],
        [0.6040543, -0.0553385, -0.1733014, 0.0791608, -0.0098934],
        [-0.1105453, 0.0464663, -0.0016129, -0.0035398, 0.0006121],
    ],
    [
        [0.2550242, 0.3805403, -0.4249709, 0.1429446, -0.0157408],
        [-0.6065428, 0.3494024, 0.1853509, -0.1013694, 0.0130244],
        [0.8123855, -1.102009, 0.4046178, -0.0811822, 0.0062981],
        [-0.453229, 0.6784475, -0.3432603, 0.0883088, -0.0084152],
        [0.0869309, -0.1306996, 0.0741446, -0.0202929, 0.002011],
    ],
    [
        [-0.0345199, 0.2656726, -0.1225365, 0.0300151, -0.0028205],
        [0.4112046, -0.572835, 0.292449, -0.0798076, 0.0079966],
        [-0.5055995, 0.4579559, -0.2616436, 0.0764841, -0.0079084],
        [0.2317509, -0.1656759, 0.1052608, -0.0321935, 0.003387],
        [-0.0375491, 0.022952, -0.0160047, 0.0050463, -0.0005364],
    ],
];

/// The published sets by their case-file name (each checked against its
/// paper before it is listed here; D201):
///
/// - `bordbar2014`: Bordbar, Węcel & Hyppänen, A line by line based weighted
///   sum of gray gases model for inhomogeneous CO₂–H₂O mixture in oxy-fired
///   combustion, Combust. Flame 161 (2014) 2435–2445, Table 1 with eqs.
///   (6)–(11): four grey gases and a window, T_ref = 1200 K, fitted to
///   HITEMP 2010 line-by-line emissivities for 0.01 ≤ M_r ≤ 4, 300 to 2400 K
///   (their section 3; the database of section 2 starts at 500 K) and
///   0.01 to 60 atm m, at 1 atm total pressure.
pub fn published() -> Vec<Model> {
    let vec2 = |a: &[[f64; 5]]| a.iter().map(|r| r.to_vec()).collect::<Vec<_>>();
    vec![Model {
        name: "bordbar2014".into(),
        source: "Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014) 2435–2445, Table 1 \
                 (doi:10.1016/j.combustflame.2014.03.013)"
            .into(),
        temperature: (300.0, 2400.0),
        ratio: (0.01, 4.0),
        form: Form::Ratio {
            t_ref: 1200.0,
            d: vec2(&BORDBAR_2014_D),
            c: BORDBAR_2014_C.iter().map(|g| vec2(g)).collect(),
        },
    }]
}

/// A published set by its case-file name.
pub fn by_name(name: &str) -> Result<Model> {
    let sets = published();
    match sets.iter().find(|s| s.name == name) {
        Some(s) => Ok(s.clone()),
        None => bail!(
            "WSGG coefficients `{name}` unknown; the sets are {}",
            sets.iter()
                .map(|s| format!("`{}`", s.name))
                .collect::<Vec<_>>()
                .join(", ")
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_gases() -> Model {
        Model::table(
            1000.0,
            vec![0.5, 20.0],
            vec![vec![0.3, 0.1], vec![0.2, -0.05]],
            (300.0, 2500.0),
        )
        .unwrap()
    }

    #[test]
    fn weights_sum_to_one_and_clamp() {
        let m = two_gases();
        let x = Mixture {
            x_h2o: 0.2,
            x_co2: 0.1,
            pressure: ATM,
        };
        let a = m.weights(&x, 1000.0);
        assert!((a[1] - 0.4).abs() < 1e-15 && (a[2] - 0.15).abs() < 1e-15);
        assert!((a.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        assert_eq!(m.weights(&x, 100.0), m.weights(&x, 300.0));
        // κ_j = K_j p_a, p_a = 0.3 atm
        let k = m.absorption(&x);
        assert!((k[0] - 0.15).abs() < 1e-15 && (k[1] - 6.0).abs() < 1e-14);
        // the emissivity of a long path is Σ a_j, of a short one the
        // Planck mean times the path
        assert!((m.emissivity(&x, 1000.0, 1e3) - 0.55).abs() < 1e-12);
        let s = 1e-6;
        assert!((m.emissivity(&x, 1000.0, s) / s - m.planck_mean(&x, 1000.0)).abs() < 1e-5);
        // optically thin slab: 2 κ_P l of each face over σT⁴ … in the
        // limit, each face receives half of 4κ_P l
        let l = 1e-5;
        let f = m.slab_wall_flux(&x, 1000.0, l);
        assert!(
            (f / (2.0 * m.planck_mean(&x, 1000.0) * l) - 1.0).abs() < 1e-3,
            "{f}"
        );
    }

    /// Bordbar et al. (2014), Table 1, against an independent evaluation of
    /// the same table (the signs read from the typeset page): the four
    /// absorption coefficients and the emissivity of 1 atm m at
    /// M_r = 1 and 1200 K, and weights that sum to at most one over the
    /// range of the fit.
    #[test]
    fn bordbar_2014_set() {
        let m = by_name("bordbar2014").unwrap();
        m.check().unwrap();
        let x = Mixture {
            x_h2o: 0.5,
            x_co2: 0.5,
            pressure: ATM,
        };
        let k = m.pressure_absorption(&x);
        // at M_r = 1, K_i is the sum of the row d_i of Table 1
        for (k, e) in k.iter().zip([0.0653283, 0.7109602, 5.6773226, 77.6011669]) {
            assert!((k / e - 1.0).abs() < 1e-12, "{k} against {e}");
        }
        // p_a = 1 atm, so s = 1 m is 1 atm m
        let eps = m.emissivity(&x, 1200.0, 1.0);
        assert!((eps - 0.445).abs() < 1e-3, "{eps}");
        for mr in [0.01, 0.125, 0.5, 1.0, 2.0, 4.0] {
            let x = Mixture {
                x_h2o: mr / (1.0 + mr),
                x_co2: 1.0 / (1.0 + mr),
                pressure: ATM,
            };
            for t in (300..=2400).step_by(100) {
                let a = m.weights(&x, f64::from(t));
                assert!(a[0] >= 0.0 && a[1..].iter().sum::<f64>() <= 1.0, "{mr} {t} {a:?}");
            }
            // the emissivity of a long path is below one and rises with it
            let e1 = m.emissivity(&x, 1500.0, 1.0);
            let e10 = m.emissivity(&x, 1500.0, 10.0);
            assert!(0.0 < e1 && e1 < e10 && e10 < 1.0, "{mr}: {e1} {e10}");
        }
    }

    #[test]
    fn bad_tables_are_refused() {
        assert!(Model::table(1000.0, vec![1.0], vec![], (300.0, 2000.0)).is_err());
        assert!(Model::table(1000.0, vec![-1.0], vec![vec![0.1]], (300.0, 2000.0)).is_err());
        assert!(Model::table(1000.0, vec![1.0], vec![vec![0.1]], (300.0, 200.0)).is_err());
        assert!(by_name("nonsense").is_err());
        assert!(by_name("bordbar2014").is_ok());
    }
}
