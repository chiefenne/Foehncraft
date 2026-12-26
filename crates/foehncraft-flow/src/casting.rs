//! What a casting run says about soundness (step 41, stage M1): when every
//! piece of the metal froze, how fast, and where the last melt was cut off
//! from its feeder.
//!
//! `[energy.melting.casting]` keeps, per cell of a melting material:
//!
//! - `solidification_time`: the time at which the last melt of the cell
//!   froze (s, on the clock of the run);
//! - `local_solidification_time`: how long the cell was mushy, from the
//!   liquidus to that moment (s);
//! - `solidification_cooling_rate`: −∂T/∂t at the criterion temperature
//!   T* (K/s), the mean from half as far above the solidus again to half as
//!   far (1.5 to 0.5 times `niyama_at`): on a fixed mesh the temperature of
//!   a cell falls in stairs, as its neighbours freeze one by one, and the
//!   rate of a single step gets worse on finer meshes;
//! - `niyama`: the criterion of Niyama, Uchida, Morikawa and Saito (AFS Cast
//!   Metals Research J. 7 (1982) 52) G/√(−∂T/∂t) with the temperature
//!   gradient G (√(K s)/m) near the end of freezing, at the temperature
//!   T* = T_s + `niyama_at` (T_l − T_s). Melt that has to flow through the mush
//!   over a long way (low G) in a short time (high rate) does not arrive:
//!   where the number is low, shrinkage pores are to be expected. The
//!   critical value belongs to the alloy and comes from measurements.
//!
//! All are −1 where the metal has not come so far. Metal that melts again
//! starts anew.
//!
//! `casting.csv` counts, per region, the pools of melt that hang together
//! through cells with a liquid fraction above `feeding_limit`, and the melt
//! in the largest: a second pool is a hot spot that no feeder reaches. At
//! the end of the run the log names the hot spots, the places that froze
//! later than all their neighbours.
//!
//! The pore itself (its gas, its size) is not modelled.

use serde::{Deserialize, Serialize};

use crate::melting::Model;
use crate::melting_front::Geometry;

/// The fields, as in the output and the restart file.
pub const FIELDS: [&str; 4] = [
    "solidification_time",
    "local_solidification_time",
    "solidification_cooling_rate",
    "niyama",
];

/// The range of the cooling rate, in heights of the criterion temperature
/// above the solidus.
const UP: f64 = 1.5;
const DOWN: f64 = 0.5;

/// Nothing to say (yet) of a cell.
const NONE: f64 = -1.0;

/// `[energy.melting.casting]`: the solidification times, the criterion of
/// Niyama and the pools of melt.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct CastingSection {
    /// Where between solidus (0) and liquidus (1) the Niyama criterion is
    /// taken (default 0.1: a tenth of the freezing range above the solidus).
    pub niyama_at: f64,
    /// The liquid fraction above which melt still flows through the mush to
    /// feed the shrinkage (default 0.3): cells above it that touch are one
    /// pool.
    pub feeding_limit: f64,
}

impl Default for CastingSection {
    fn default() -> Self {
        Self {
            niyama_at: 0.1,
            feeding_limit: 0.3,
        }
    }
}

impl CastingSection {
    /// Whether the numbers fit.
    pub(crate) fn fits(&self) -> bool {
        self.niyama_at > 0.0
            && self.niyama_at <= 0.5
            && self.feeding_limit >= 0.0
            && self.feeding_limit < 1.0
    }
}

/// The record of one cell: the four fields, and what they need on the way.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Record {
    out: [f64; 4],
    /// The times at which it left the liquidus and came to the upper end of
    /// the range of the cooling rate, and G at the criterion temperature.
    way: [f64; 4],
}

const BLANK: Record = Record {
    out: [NONE; 4],
    way: [NONE; 4],
};

/// The places of `Record::way` (one is free: the fields travel in pairs).
const FROM: usize = 0;
const UPPER: usize = 2;
const SLOPE: usize = 3;

/// A pool count of one region.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Pools {
    /// How many pools of melt do not touch each other.
    pub count: usize,
    /// The melt in the largest of them (m³).
    pub largest: f64,
}

/// A place that froze later than all its neighbours.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HotSpot {
    /// The centre of one of its cells (m).
    pub place: [f64; 3],
    /// When it froze (s).
    pub time: f64,
}

/// The records of all cells.
#[derive(Debug, Clone)]
pub struct Casting {
    /// The settings.
    pub settings: CastingSection,
    geo: Geometry,
    /// The centres of the cells (m).
    centre: Vec<[f64; 3]>,
    cells: Vec<Record>,
    /// What the last step changed, to take it back.
    undo: Vec<(u32, Record)>,
}

/// What the end of a step tells.
pub struct Step<'a> {
    /// T of the new and of the old level (K).
    pub t: [&'a [f64]; 2],
    /// The liquid fraction of the new and of the old level.
    pub f: [&'a [f64]; 2],
    /// The time at the end of the step and its length (s).
    pub time: f64,
    /// Δt (s).
    pub dt: f64,
}

impl Casting {
    /// Nothing has frozen yet.
    pub fn new(settings: CastingSection, geo: Geometry, centre: Vec<[f64; 3]>) -> Self {
        let n = geo.volume.len();
        Self {
            settings,
            geo,
            centre,
            cells: vec![BLANK; n],
            undo: Vec::new(),
        }
    }

    /// Reads a finished time step.
    pub fn advance<'a>(
        &mut self,
        s: &Step<'_>,
        melting: &[u32],
        model: &dyn Fn(usize) -> Option<&'a Model>,
    ) {
        self.undo.clear();
        for &c in melting {
            let j = c as usize;
            let Some(m) = model(j) else { continue };
            let ([t, told], [f, fold]) = ([s.t[0][j], s.t[1][j]], [s.f[0][j], s.f[1][j]]);
            // the moment the cell came down to `at` within the step
            let falls = |at: f64| told > at && t <= at;
            let when = |at: f64| s.time - s.dt * (at - t) / (told - t);
            let mut r = self.cells[j];
            if f >= 1.0 {
                r = BLANK;
            } else if fold >= 1.0 || r.way[FROM] < 0.0 {
                r = BLANK;
                r.way[FROM] = if falls(m.liquidus) {
                    when(m.liquidus)
                } else {
                    s.time
                };
            }
            // T* ± half of its height above the solidus
            let high = self.settings.niyama_at * (m.liquidus - m.solidus);
            let at = |x: f64| m.solidus + x * high;
            if high > 0.0 {
                if falls(at(UP)) {
                    r.way[UPPER] = when(at(UP));
                }
                if falls(at(1.0)) {
                    let g = self.gradient(j, s.t[0]);
                    r.way[SLOPE] = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                }
                if falls(at(DOWN)) && r.way[UPPER] >= 0.0 && r.way[SLOPE] >= 0.0 {
                    let rate = (UP - DOWN) * high / (when(at(DOWN)) - r.way[UPPER]);
                    r.out[2] = rate;
                    r.out[3] = r.way[SLOPE] / rate.sqrt();
                }
            }
            if f <= 0.0 && fold > 0.0 {
                // the part of the step in which the last melt froze, by heat
                let latent = m.latent * fold;
                let cp = m.cp.at(m.solidus);
                let part = latent / (latent + cp * (m.solidus - t).max(0.0));
                r.out[0] = s.time - s.dt * (1.0 - part);
                r.out[1] = r.out[0] - r.way[FROM];
            } else if f > 0.0 {
                r.out[0] = NONE;
                r.out[1] = NONE;
            }
            if r != self.cells[j] {
                self.undo.push((c, self.cells[j]));
                self.cells[j] = r;
            }
        }
    }

    /// Takes the last step back.
    pub fn step_back(&mut self) {
        for (c, r) in self.undo.drain(..) {
            self.cells[c as usize] = r;
        }
    }

    /// ∇T in cell `c` from its neighbours of the same material: least
    /// squares, weighted with 1/d². Directions without a neighbour (a mesh
    /// of one layer) have none.
    fn gradient(&self, c: usize, t: &[f64]) -> [f64; 3] {
        let g = &self.geo;
        let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
        for &f in &g.faces[g.ptr[c] as usize..g.ptr[c + 1] as usize] {
            let f = f as usize;
            if g.split[f] {
                continue;
            }
            let own = g.owner[f] as usize == c;
            let n = if own { g.neighbour[f] } else { g.owner[f] } as usize;
            let d = if own {
                g.reach[f]
            } else {
                g.reach[f].map(|x| -x)
            };
            let w = 1.0 / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            for i in 0..3 {
                b[i] += w * d[i] * (t[n] - t[c]);
                for k in 0..3 {
                    a[i][k] += w * d[i] * d[k];
                }
            }
        }
        // (a small diagonal gives nothing where nothing is known)
        let small = 1e-9 * (a[0][0] + a[1][1] + a[2][2]).max(f64::MIN_POSITIVE);
        for (i, row) in a.iter_mut().enumerate() {
            row[i] += small;
        }
        solve(a, b)
    }

    /// The pools of the melt per region, `region` per cell of the melting
    /// materials, `f` the liquid fractions.
    pub fn pools(
        &self,
        f: &[f64],
        melting: &[u32],
        region: &dyn Fn(usize) -> usize,
        n: usize,
    ) -> Vec<Pools> {
        let g = &self.geo;
        let mut out = vec![Pools::default(); n];
        let mut open = vec![false; f.len()];
        for &c in melting {
            open[c as usize] = f[c as usize] > self.settings.feeding_limit;
        }
        let mut next = Vec::new();
        for &c in melting {
            let c = c as usize;
            if !std::mem::take(&mut open[c]) {
                continue;
            }
            next.push(c);
            let mut melt = 0.0;
            while let Some(c) = next.pop() {
                melt += f[c].min(1.0) * g.volume[c];
                for &k in &g.faces[g.ptr[c] as usize..g.ptr[c + 1] as usize] {
                    let k = k as usize;
                    if g.split[k] {
                        continue;
                    }
                    for n in [g.owner[k] as usize, g.neighbour[k] as usize] {
                        if std::mem::take(&mut open[n]) {
                            next.push(n);
                        }
                    }
                }
            }
            if let Some(p) = out.get_mut(region(c)) {
                p.count += 1;
                p.largest = p.largest.max(melt);
            }
        }
        out
    }

    /// The hot spots among the cells that have frozen, the latest first.
    pub fn hot_spots(&self, melting: &[u32]) -> Vec<HotSpot> {
        let g = &self.geo;
        let time = |c: usize| self.cells[c].out[0];
        let mut done = vec![false; self.cells.len()];
        let mut out = Vec::new();
        for &c in melting {
            let c = c as usize;
            if time(c) < 0.0 || done[c] {
                continue;
            }
            // cells that froze in the same step belong together
            let (mut next, mut last) = (vec![c], true);
            done[c] = true;
            while let Some(i) = next.pop() {
                for &k in &g.faces[g.ptr[i] as usize..g.ptr[i + 1] as usize] {
                    let k = k as usize;
                    if g.split[k] {
                        continue;
                    }
                    for n in [g.owner[k] as usize, g.neighbour[k] as usize] {
                        if time(n) == time(c) {
                            if !std::mem::replace(&mut done[n], true) {
                                next.push(n);
                            }
                        } else if time(n) > time(c) || time(n) < 0.0 {
                            last = false;
                        }
                    }
                }
            }
            if last {
                out.push(HotSpot {
                    place: self.centre[c],
                    time: time(c),
                });
            }
        }
        out.sort_by(|a, b| b.time.total_cmp(&a.time));
        out
    }

    /// The values of field `i` of [`FIELDS`] per cell.
    pub fn field(&self, i: usize) -> Vec<f64> {
        self.cells.iter().map(|r| r.out[i]).collect()
    }

    /// What goes with field `i` in the restart file.
    pub fn way(&self, i: usize) -> Vec<f64> {
        self.cells.iter().map(|r| r.way[i]).collect()
    }

    /// Field `i` of [`FIELDS`] of a restart file and what goes with it.
    pub fn load(&mut self, i: usize, out: &[f64], way: &[f64]) {
        for (r, (&o, &w)) in self.cells.iter_mut().zip(out.iter().zip(way)) {
            r.out[i] = o;
            r.way[i] = w;
        }
    }
}

/// a x = b by Cramer's rule (a symmetric, positive definite).
fn solve(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&a);
    if d == 0.0 {
        return [0.0; 3];
    }
    [0, 1, 2].map(|i| {
        let mut m = a;
        for (row, &x) in m.iter_mut().zip(&b) {
            row[i] = x;
        }
        det(&m) / d
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::materials::Curve;
    use crate::melting::Path;

    /// A row of `n` cells of 1 m, all of one metal.
    fn row(n: usize) -> Geometry {
        let k = n - 1;
        let mut ptr = vec![0];
        let mut faces = Vec::new();
        for c in 0..n {
            faces.extend((c.max(1) - 1..=c).filter(|f| *f < k && (*f == c || *f + 1 == c)));
            ptr.push(faces.len() as u32);
        }
        Geometry {
            ptr,
            faces: faces.iter().map(|f| *f as u32).collect(),
            owner: (0..k as u32).collect(),
            neighbour: (1..=k as u32).collect(),
            area: vec![[1.0, 0.0, 0.0]; k],
            reach: vec![[1.0, 0.0, 0.0]; k],
            back: vec![[0.0; 3]; k],
            split: vec![false; k],
            volume: vec![2.0; n],
        }
    }

    fn model() -> Model {
        Model {
            solidus: 800.0,
            liquidus: 900.0,
            path: Path::Linear,
            latent: 4e5,
            cp: Curve::constant(1000.0),
            k: Curve::constant(100.0),
            drag: 1.0,
            rho: None,
        }
    }

    fn casting(n: usize) -> Casting {
        let centre = (0..n).map(|c| [c as f64, 0.0, 0.0]).collect();
        Casting::new(CastingSection::default(), row(n), centre)
    }

    #[test]
    fn a_cell_keeps_its_times_its_rate_and_the_criterion() {
        let (m, cells) = (model(), [0, 1, 2]);
        let mut k = casting(3);
        let mut step = |t: [f64; 3], old: [f64; 3], time: f64| {
            let f = |t: [f64; 3]| t.map(|t| m.fraction(t, 0.0));
            let s = Step {
                t: [&t, &old],
                f: [&f(t), &f(old)],
                time,
                dt: 2.0,
            };
            k.advance(&s, &cells, &|_| Some(&m));
            k.clone()
        };
        // the middle cell passes the liquidus after half of the first step
        let (a, b) = ([870.0, 890.0, 910.0], [890.0, 910.0, 930.0]);
        assert_eq!(step(a, b, 2.0).cells[1].way[FROM], 1.0);
        // 815 and 810 K in this one, 20 K/m; 805 K in the next: 10 K in
        // 0.4 + 0.6 s
        let c = [787.0, 807.0, 827.0];
        let mid = step(c, a, 4.0).cells[1];
        assert_eq!(mid.out[2], NONE);
        let d = [780.0, 800.5, 820.0];
        let r = step(d, c, 6.0).cells[1];
        assert_eq!(r.out[0], NONE);
        let took = 2.0 * 8.0 / 83.0 + 2.0 * 2.0 / 6.5;
        assert!((r.out[2] - 10.0 / took).abs() < 1e-9, "{r:?}");
        assert!(
            (r.out[3] - 20.0 * (took / 10.0).sqrt()).abs() < 1e-6,
            "{r:?}"
        );
        // it is solid in the next: 0.005 of melt give 2000 J/kg, the 19 K
        // below the solidus 19 000 J/kg
        let e = [761.0, 781.0, 800.5];
        let mut end = step(e, d, 8.0);
        let o = end.cells[1].out;
        assert!((o[0] - (6.0 + 2.0 * 2.0 / 21.0)).abs() < 1e-9 && o[1] == o[0] - 1.0);
        // which can be taken back
        end.step_back();
        assert_eq!(end.cells[1], r);
        // melting forgets it
        assert_eq!(step([950.0; 3], e, 10.0).cells[1], BLANK);
    }

    #[test]
    fn melt_that_is_cut_off_is_a_pool_of_its_own() {
        let k = casting(6);
        let cells: Vec<u32> = (0..6).collect();
        let f = [1.0, 0.5, 0.2, 0.9, 1.0, 0.0];
        let p = k.pools(&f, &cells, &|_| 0, 1)[0];
        assert_eq!(p.count, 2);
        assert!((p.largest - 3.8).abs() < 1e-12);
    }

    #[test]
    fn a_hot_spot_freezes_after_all_its_neighbours() {
        let mut k = casting(7);
        let way = [NONE; 7];
        k.load(0, &[1.0, 5.0, 5.0, 2.0, 3.0, 4.0, 4.0], &way);
        let cells: Vec<u32> = (0..7).collect();
        let s = k.hot_spots(&cells);
        assert_eq!(s.iter().map(|s| s.time).collect::<Vec<_>>(), [5.0, 4.0]);
        assert_eq!(s[0].place[0], 1.0);
        // melt beside it: not yet
        k.load(0, &[1.0, 5.0, 5.0, NONE, 3.0, 4.0, 4.0], &way);
        assert_eq!(k.hot_spots(&cells).len(), 1);
    }
}
