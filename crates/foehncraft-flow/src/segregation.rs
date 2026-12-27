//! Macrosegregation of a binary alloy (step 41, stage M2): the solute that
//! the melt carries through the mush, and what it does to the freezing and
//! to the flow.
//!
//! Each cell keeps the mean mass fraction C of the solute in all of its
//! metal. Only the melt moves, so the melt carries it (the mixture model of
//! Bennon & Incropera, Int. J. Heat Mass Transfer 30 (1987) 2161, with one
//! density for both phases):
//!
//! ρ ∂C/∂t + ∇·(ρ **u** C_l) = ∇·(ρ f D ∇C_l)
//!
//! with the velocity **u** of the mixture and the mass fraction C_l in the
//! melt. How C_l follows from C and the liquid fraction f is the `path` of
//! the alloy:
//!
//! - the lever rule, C_l = C/(f + k (1 − f)): the solid is in equilibrium;
//! - Scheil, dC_l/C_l = −(1 − k) df/f: the solid keeps what it took. Then a
//!   cell also remembers the mass fraction C′ of a closed cell that would
//!   have come to its C_l and f, C′ = C_l f^(1−k). Solute that flows in or
//!   out changes C_l by ΔC/f, and C′ with it.
//!
//! The melt holds no more than the eutectic mass fraction. The liquidus of
//! a cell follows its solute, T_m − (T_m − T_l) C/C₀ (C′ with Scheil), so
//! melt that is enriched freezes later: this is how channels form. The
//! force of the buoyancy takes the solute too, −ρ β_C (C_l − C₀) **g**.
//!
//! The solute equation is solved after the energy equation of a time step,
//! explicitly in as many parts of the step as its Courant number needs, with
//! face values of second order that make no new extremes. What leaves a
//! cell enters its neighbour, so the solute of a closed domain stays to
//! round-off. The module runs on the host.

use serde::{Deserialize, Serialize};

use crate::melting::{Model, Path, Range};
use crate::melting_front::Geometry;

/// The mean mass fraction of the solute, as in the output and the restart
/// file (with C′ as its second level).
pub const FIELD: &str = "solute";

/// The mass fraction in the melt (output only; 0 where there is none).
pub const FIELD_MELT: &str = "solute_melt";

/// The largest Courant number of a part of a step.
const COURANT: f64 = 0.4;

/// Below this liquid fraction a cell keeps its C′.
const LEAST: f64 = 1e-3;

/// `[materials.<name>.melting.solute]`: the solute of a binary alloy with
/// `path = "lever"` or `"scheil"`. The liquidus of the material is that of
/// the `initial` mass fraction.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct SoluteSection {
    /// The mass fraction of the solute in the alloy at the start, and of
    /// melt that flows in (kg/kg).
    pub initial: f64,
    /// The expansion of the melt by the solute, β_C = −(1/ρ) ∂ρ/∂C (per
    /// mass fraction): > 0 where the solute makes the melt lighter.
    pub expansion: f64,
    /// The diffusivity of the solute in the melt (m²/s).
    pub diffusivity: f64,
}

/// The solute model of a material.
#[derive(Debug, Clone, PartialEq)]
pub struct SoluteModel {
    /// The section.
    pub section: SoluteSection,
    /// The eutectic temperature (K).
    pub eutectic: f64,
}

impl SoluteModel {
    /// The mass fraction of the eutectic melt.
    fn most(&self, m: &Model) -> f64 {
        match m.path {
            Path::Lever(tm, _) | Path::Scheil(tm, _) => {
                self.section.initial * (tm - self.eutectic) / (tm - m.liquidus)
            }
            _ => f64::INFINITY,
        }
    }
}

/// The mass fraction in the melt of a cell with the state [C, C′] at the
/// liquid fraction `f`, without the bound of the eutectic.
fn free_melt(m: &Model, [c, path]: [f64; 2], f: f64) -> f64 {
    let f = f.clamp(0.0, 1.0);
    match m.path {
        Path::Lever(_, k) => c / (f + k * (1.0 - f)),
        Path::Scheil(_, k) => path * f.max(LEAST).powf(k - 1.0),
        _ => c,
    }
}

/// The melting range of a cell with the state [C, C′].
pub(crate) fn range(m: &Model, [c, path]: [f64; 2]) -> Range<'_> {
    let whole = m.range();
    let (Some(s), (tm, x)) = (
        m.solute.as_ref(),
        match m.path {
            Path::Lever(tm, _) => (tm, c),
            Path::Scheil(tm, _) => (tm, path),
            _ => return whole,
        },
    ) else {
        return whole;
    };
    let drop = (tm - m.liquidus) * (x / s.section.initial).max(1e-6);
    let liquidus = (tm - drop).max(s.eutectic);
    let solidus = match m.path {
        Path::Lever(_, k) => (tm - drop / k).max(s.eutectic),
        _ => s.eutectic,
    };
    Range {
        solidus,
        liquidus,
        path: &m.path,
    }
}

/// How the solute of one region lies (`segregation.csv`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spread {
    /// The mean of C over the volume.
    pub mean: f64,
    /// The smallest and the largest C.
    pub range: [f64; 2],
    /// The root mean square of C/C₀ − 1.
    pub deviation: f64,
}

/// The solute of the cells.
#[derive(Debug, Clone)]
pub struct Solute {
    geo: Geometry,
    /// [C, C′] per cell.
    state: Vec<[f64; 2]>,
    /// The state before the last step, and the last valid one.
    old: Vec<[f64; 2]>,
    valid: Option<Vec<[f64; 2]>>,
    /// The parts of the last step.
    pub parts: usize,
}

impl Solute {
    /// The start state, at the liquid fractions `f`.
    pub fn new<'a>(geo: Geometry, model: &dyn Fn(usize) -> Option<&'a Model>) -> Self {
        let state: Vec<_> = (0..geo.volume.len())
            .map(|c| {
                let s = model(c).and_then(|m| m.solute.as_ref());
                s.map_or([0.0; 2], |s| [s.section.initial; 2])
            })
            .collect();
        Self {
            geo,
            old: state.clone(),
            valid: None,
            state,
            parts: 0,
        }
    }

    /// The state [C, C′] of cell `c`.
    pub fn at(&self, c: usize) -> [f64; 2] {
        self.state[c]
    }

    /// The mass fraction in the melt of cell `c` at the liquid fraction `f`:
    /// that of the eutectic at most beside crystals, its own C without.
    pub fn melt(&self, m: &Model, c: usize, f: f64) -> f64 {
        if f >= 1.0 {
            return self.state[c][0];
        }
        let most = m.solute.as_ref().map_or(f64::INFINITY, |s| s.most(m));
        free_melt(m, self.state[c], f).min(most)
    }

    /// Carries the solute over a step `dt` with the mass fluxes `flux` of
    /// the faces (kg/s, out of the owner), at the liquid fractions `f` and
    /// densities `rho` of its end.
    pub fn advance<'a>(
        &mut self,
        f: &[f64],
        rho: &[f64],
        flux: &[f64],
        dt: f64,
        model: &dyn Fn(usize) -> Option<&'a Model>,
    ) {
        self.old.clone_from(&self.state);
        let n = self.state.len();
        let g = &self.geo;
        let ni = g.neighbour.len();
        // what a cell holds per change of C_l
        let holds = |m: &Model, f: f64| match m.path {
            Path::Lever(_, k) => f + k * (1.0 - f),
            _ => f.max(LEAST),
        };
        // ρ D f S/d between two cells with melt
        let conduct: Vec<f64> = (0..ni)
            .map(|i| {
                let (o, k) = (g.owner[i] as usize, g.neighbour[i] as usize);
                let Some(s) = model(o)
                    .and_then(|m| m.solute.as_ref())
                    .filter(|_| !g.split[i])
                else {
                    return 0.0;
                };
                let (r, a) = (g.reach[i], g.area[i]);
                let across = r[0] * a[0] + r[1] * a[1] + r[2] * a[2];
                let long = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
                let melt = f[o].min(f[k]).clamp(0.0, 1.0);
                rho[o] * s.section.diffusivity * melt * across / long
            })
            .collect();
        let mut leaves = vec![0.0; n];
        for (i, &q) in flux.iter().enumerate() {
            let o = g.owner[i] as usize;
            leaves[o] += q.max(0.0);
            if i < ni {
                let k = g.neighbour[i] as usize;
                leaves[k] += (-q).max(0.0);
                leaves[o] += conduct[i];
                leaves[k] += conduct[i];
            }
        }
        let mut courant = 0.0f64;
        for c in 0..n {
            if let Some(m) = model(c).filter(|m| m.solute.is_some()) {
                let room = rho[c] * g.volume[c] * holds(m, f[c].clamp(0.0, 1.0));
                courant = courant.max(leaves[c] * dt / room);
            }
        }
        self.parts = ((courant / COURANT).ceil() as usize).max(1);
        let h = dt / self.parts as f64;
        let mut melt = vec![0.0; n];
        for _ in 0..self.parts {
            for (c, x) in melt.iter_mut().enumerate() {
                *x = model(c).map_or(0.0, |m| self.melt(m, c, f[c]));
            }
            let slope: Vec<[f64; 3]> = (0..n)
                .map(|c| {
                    if f[c] > 0.0 && model(c).is_some_and(|m| m.solute.is_some()) {
                        g.slope(c, &melt, &|k| f[k] > 0.0)
                    } else {
                        [0.0; 3]
                    }
                })
                .collect();
            let mut gain = vec![0.0; n];
            // what the second order carries more than the upwind value, per
            // interior face from the owner to the neighbour
            let mut extra = vec![0.0; ni];
            for (i, &q) in flux.iter().enumerate() {
                let o = g.owner[i] as usize;
                if i >= ni {
                    // melt that flows in is that of the start
                    let x = if q < 0.0 {
                        model(o)
                            .and_then(|m| m.solute.as_ref())
                            .map_or(0.0, |s| s.section.initial)
                    } else {
                        melt[o]
                    };
                    gain[o] -= q * x;
                    continue;
                }
                if g.split[i] {
                    continue;
                }
                let k = g.neighbour[i] as usize;
                let (up, down, side) = if q >= 0.0 { (o, k, 1.0) } else { (k, o, -1.0) };
                let step = melt[down] - melt[up];
                let r = g.reach[i];
                let s = slope[up];
                let ahead = 2.0 * side * (s[0] * r[0] + s[1] * r[1] + s[2] * r[2]) - step;
                // (van Leer's mean of the differences before and after)
                let half = if ahead * step > 0.0 {
                    ahead * step / (ahead + step)
                } else {
                    0.0
                };
                let through = q * melt[up] - conduct[i] * (melt[k] - melt[o]);
                gain[o] -= through;
                gain[k] += through;
                extra[i] = q * half;
            }
            // (Zalesak 1979, J. Comput. Phys. 31, 335: no more of it than
            // keeps the melt of a cell between the least and the most that
            // the melt around it had; the slope across the flow would lift a
            // plume above its source)
            let mut range: Vec<[f64; 2]> = melt.iter().map(|&x| [x, x]).collect();
            let mut sums = vec![[0.0; 2]; n];
            for (i, &x) in extra.iter().enumerate() {
                let (o, k) = (g.owner[i] as usize, g.neighbour[i] as usize);
                if g.split[i] {
                    continue;
                }
                if f[o] > 0.0 && f[k] > 0.0 {
                    for (a, b) in [(o, k), (k, o)] {
                        range[a] = [range[a][0].min(melt[b]), range[a][1].max(melt[b])];
                    }
                }
                let (into, out) = if x >= 0.0 { (k, o) } else { (o, k) };
                sums[into][1] += x.abs();
                sums[out][0] += x.abs();
            }
            let share: Vec<[f64; 2]> = (0..n)
                .map(|c| {
                    let Some(m) = model(c).filter(|m| m.solute.is_some()) else {
                        return [1.0; 2];
                    };
                    let room = rho[c] * g.volume[c] * holds(m, f[c].clamp(0.0, 1.0)) / h;
                    let now = melt[c] + gain[c] / room;
                    let part = |space: f64, x: f64| {
                        if x > 0.0 {
                            (space.max(0.0) * room / x).min(1.0)
                        } else {
                            1.0
                        }
                    };
                    let [least, most] = range[c];
                    [part(now - least, sums[c][0]), part(most - now, sums[c][1])]
                })
                .collect();
            for (i, &x) in extra.iter().enumerate() {
                let (o, k) = (g.owner[i] as usize, g.neighbour[i] as usize);
                let (into, out) = if x >= 0.0 { (k, o) } else { (o, k) };
                let through = x * share[into][1].min(share[out][0]);
                gain[o] -= through;
                gain[k] += through;
            }
            for c in 0..n {
                let Some(m) = model(c).filter(|m| m.solute.is_some()) else {
                    continue;
                };
                let more = gain[c] * h / (rho[c] * g.volume[c]);
                let [x, path] = &mut self.state[c];
                *x += more;
                if let Path::Scheil(_, k) = m.path {
                    let l = f[c].clamp(0.0, 1.0);
                    if l >= 1.0 {
                        *path = *x;
                    } else if l > LEAST {
                        *path = (*path + more * l.powf(-k)).max(0.0);
                    }
                }
            }
        }
    }

    /// How the solute lies in the cells for which `within` holds.
    pub fn spread<'a>(
        &self,
        model: &dyn Fn(usize) -> Option<&'a Model>,
        within: &dyn Fn(usize) -> bool,
    ) -> Option<Spread> {
        let (mut volume, mut sum, mut square) = (0.0, 0.0, 0.0);
        let mut range = [f64::INFINITY, f64::NEG_INFINITY];
        for (c, [x, _]) in self.state.iter().enumerate() {
            let Some(s) = model(c)
                .and_then(|m| m.solute.as_ref())
                .filter(|_| within(c))
            else {
                continue;
            };
            let v = self.geo.volume[c];
            volume += v;
            sum += v * x;
            square += v * (x / s.section.initial - 1.0).powi(2);
            range = [range[0].min(*x), range[1].max(*x)];
        }
        (volume > 0.0).then(|| Spread {
            mean: sum / volume,
            range,
            deviation: (square / volume).sqrt(),
        })
    }

    /// Takes the last step back.
    pub fn step_back(&mut self) {
        self.state.clone_from(&self.old);
    }

    /// Keeps the state as the last valid one.
    pub fn keep_valid(&mut self) {
        self.valid = Some(self.state.clone());
    }

    /// The last valid state back.
    pub fn rewind(&mut self) {
        if let Some(v) = &self.valid {
            self.state.clone_from(v);
        }
    }

    /// C and C′ for the restart file and the fields.
    pub fn levels(&self) -> [Vec<f64>; 2] {
        [0, 1].map(|i| self.state.iter().map(|s| s[i]).collect())
    }

    /// The state of a restart file.
    pub fn load(&mut self, c: &[f64], path: &[f64]) {
        self.state = c.iter().zip(path).map(|(&c, &p)| [c, p]).collect();
        self.old.clone_from(&self.state);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::casting::tests::row;
    use crate::materials::Curve;

    const TM: f64 = 933.5;
    const TL: f64 = 918.2;
    const K: f64 = 0.17;

    fn alloy(path: Path) -> Model {
        Model {
            solidus: 821.0,
            liquidus: TL,
            path,
            latent: 3.9e5,
            cp: Curve::constant(1000.0),
            k: Curve::constant(100.0),
            drag: 1.0,
            rho: None,
            solute: Some(SoluteModel {
                section: SoluteSection {
                    initial: 0.045,
                    expansion: 0.0,
                    diffusivity: 0.0,
                },
                eutectic: 821.0,
            }),
        }
    }

    /// The range of a cell follows its solute, and the melt of a cell has
    /// the mass fraction that belongs to its temperature.
    #[test]
    fn the_range_follows_the_solute() {
        for path in [Path::Lever(TM, K), Path::Scheil(TM, K)] {
            let m = alloy(path);
            for c in [0.03, 0.045, 0.09] {
                let r = range(&m, [c, c]);
                assert!((r.liquidus - (TM - (TM - TL) * c / 0.045)).abs() < 1e-9);
                assert!(r.solidus >= 821.0);
                let t = 0.5 * (r.liquidus + r.solidus);
                let melt = free_melt(&m, [c, c], r.fraction(t, 0.0));
                assert!((melt - 0.045 * (TM - t) / (TM - TL)).abs() < 1e-12);
            }
        }
    }

    /// A square of `n` by `n` cells of 1 m with its inner faces, and the
    /// volume that crosses them in the vortex ψ = sin² sin² (m³/s).
    fn vortex(n: usize) -> (Geometry, Vec<f64>) {
        let psi = |i: usize, j: usize| {
            let s = |i: usize| (std::f64::consts::PI * i as f64 / n as f64).sin().powi(2);
            s(i) * s(j)
        };
        let (mut owner, mut neighbour, mut area) = (Vec::new(), Vec::new(), Vec::new());
        let mut flux = Vec::new();
        let mut of = vec![Vec::new(); n * n];
        for j in 0..n {
            for i in 0..n {
                let c = j * n + i;
                let mut face = |k: usize, a: [f64; 3], q: f64| {
                    for x in [c, k] {
                        of[x].push(owner.len() as u32);
                    }
                    owner.push(c as u32);
                    neighbour.push(k as u32);
                    area.push(a);
                    flux.push(q);
                };
                if i + 1 < n {
                    face(c + 1, [1.0, 0.0, 0.0], psi(i + 1, j + 1) - psi(i + 1, j));
                }
                if j + 1 < n {
                    face(c + n, [0.0, 1.0, 0.0], psi(i, j + 1) - psi(i + 1, j + 1));
                }
            }
        }
        let mut ptr = vec![0];
        for f in &of {
            ptr.push(ptr[ptr.len() - 1] + f.len() as u32);
        }
        let nf = owner.len();
        let geo = Geometry {
            ptr,
            faces: of.concat(),
            owner,
            neighbour,
            reach: area.clone(),
            area,
            back: vec![[0.0; 3]; nf],
            split: vec![false; nf],
            volume: vec![1.0; n * n],
        };
        (geo, flux)
    }

    /// Melt that turns in a square keeps the solute of a spot between the
    /// least and the most that it had, and its sum.
    #[test]
    fn a_vortex_makes_no_new_extremes() {
        let n = 24;
        let m = alloy(Path::Lever(TM, K));
        let model = |_: usize| Some(&m);
        let (geo, flux) = vortex(n);
        let mut s = Solute::new(geo, &model);
        let f = vec![1.0; n * n];
        let (low, high) = (0.03, 0.09);
        for (c, x) in s.state.iter_mut().enumerate() {
            let (i, j) = (c % n, c / n);
            let spot = (5..11).contains(&i) && (9..15).contains(&j);
            *x = [if spot { high } else { low }; 2];
        }
        let sum = |s: &Solute| s.state.iter().map(|x| x[0]).sum::<f64>();
        let start = sum(&s);
        for _ in 0..200 {
            s.advance(&f, &vec![1.0; n * n], &flux, 1.0, &model);
            for x in &s.state {
                assert!(x[0] > low - 1e-12 && x[0] < high + 1e-12, "{}", x[0]);
            }
        }
        assert!((sum(&s) / start - 1.0).abs() < 1e-12);
        // it is still a spot, not a smear
        let top = s.state.iter().map(|x| x[0]).fold(0.0, f64::max);
        assert!(top > 0.045, "{top}");
    }

    /// Melt that flows through a mush whose isotherms move with the speed V
    /// (Flemings & Nereo, Trans. AIME 239 (1967) 1449, in one direction):
    /// C_l/C₀ = ((f − w)/(1 − w))^−(1−k) with w = u/V, and the metal keeps
    /// C = C₀ + w (C_l − C₀).
    #[test]
    fn melt_that_feeds_the_mush_leaves_the_exact_solute() {
        let (n, w, dt) = (400, -0.1, 0.25);
        let m = alloy(Path::Scheil(TM, K));
        let model = |_: usize| Some(&m);
        let geo = row(n);
        // (cells of 1 m and 2 m³ in the row: ρ u S per volume 2 S)
        let mut s = Solute::new(geo, &model);
        let rho = vec![1.0; n];
        let flux = vec![2.0 * w; n - 1];
        // T = T_l + G (x − V t), V = 1 m/s
        let grade = 0.25;
        let end = 200.0;
        let mut f = vec![1.0; n];
        let steps = (end / dt) as usize;
        for i in 1..=steps {
            let t = i as f64 * dt;
            for (c, f) in f.iter_mut().enumerate() {
                let r = range(&m, s.at(c));
                *f = r.fraction(TL + grade * (c as f64 - t), 1.0);
            }
            s.advance(&f, &rho, &flux, dt, &model);
        }
        let mut worst = 0.0f64;
        for (c, f) in f.iter().enumerate().take(190).skip(60) {
            let melt = (TM - TL - grade * (c as f64 - end)) / (TM - TL);
            let exact = w + (1.0 - w) * melt.powf(-1.0 / (1.0 - K));
            worst = worst.max((f - exact).abs());
            let mean = 1.0 + w * (melt - 1.0);
            worst = worst.max((s.at(c)[0] / 0.045 - mean).abs());
        }
        assert!(worst < 5e-3, "{worst}");
        // (nothing flows through the ends of the row)
        let total: f64 = s.state.iter().map(|x| x[0]).sum();
        assert!((total / (0.045 * n as f64) - 1.0).abs() < 1e-12);
    }

    /// A step taken back and a restart give the same state.
    #[test]
    fn a_step_back_and_a_restart_keep_the_solute() {
        let m = alloy(Path::Lever(TM, K));
        let model = |_: usize| Some(&m);
        let mut s = Solute::new(row(5), &model);
        let f = [0.2, 0.5, 0.8, 1.0, 1.0];
        s.advance(&f, &[1.0; 5], &[-0.1; 4], 1.0, &model);
        let kept = s.state.clone();
        assert_ne!(kept[1], [0.045; 2]);
        s.advance(&f, &[1.0; 5], &[-0.1; 4], 1.0, &model);
        s.step_back();
        assert_eq!(s.state, kept);
        let [c, path] = s.levels();
        let mut other = Solute::new(row(5), &model);
        other.load(&c, &path);
        assert_eq!(other.state, kept);
    }
}
