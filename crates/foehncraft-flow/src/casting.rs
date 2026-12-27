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
//! With their keys (stage M3) the structure that the metal gets, by
//! correlations over the cooling of the cell, no grain is resolved:
//!
//! - `dendrite_arm_spacing`: λ₂ = C t_sⁿ, the ripening of the secondary arms
//!   over the local solidification time t_s (Kattamis and Flemings; n is
//!   about a third);
//! - `grain_size`: d = a + b/(Q √(−∂T/∂t)) (Easton and StJohn, Metall. Mater.
//!   Trans. A 39 (2008) 1530) with the cooling rate of the melt just above
//!   its liquidus and the growth restriction Q = (T_m − T_l)(1 − k);
//! - `hot_tear_index`: the time a cell spends with 10 to 1 % of melt, when a
//!   strain pulls the grains apart and hardly any melt gets there, over the
//!   time from 60 to 10 %, when melt still heals a gap (Clyne and Davies,
//!   Brit. Foundryman 74 (1981) 65). It compares places and alloys; it knows
//!   no strain.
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

use crate::melting::{Model, Path};
use crate::melting_front::Geometry;

/// The fields, as in the output and the restart file.
pub const FIELDS: [&str; 7] = [
    "solidification_time",
    "local_solidification_time",
    "solidification_cooling_rate",
    "niyama",
    "dendrite_arm_spacing",
    "grain_size",
    "hot_tear_index",
];

/// How many of them there are without the keys of stage M3.
const SOUNDNESS: usize = 4;

/// The liquid fractions of the index of Clyne and Davies: melt flows freely
/// down to the first, heals a gap down to the second and is locked in until
/// the last.
const TEAR: [f64; 3] = [0.6, 0.1, 0.01];

/// Where above the liquidus the cooling rate of the grain size begins, in
/// parts of the freezing range.
const ABOVE_LIQUIDUS: f64 = 0.1;

/// The range of the cooling rate, in heights of the criterion temperature
/// above the solidus.
const UP: f64 = 1.5;
const DOWN: f64 = 0.5;

/// Nothing to say (yet) of a cell.
const NONE: f64 = -1.0;

/// `[energy.melting.casting] dendrite_arm_spacing`: λ₂ = C t_sⁿ.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ArmSpacing {
    /// The spacing after a local solidification time of 1 s (m).
    pub coefficient: f64,
    /// The exponent n of the time (default 1/3).
    #[serde(default = "third")]
    pub exponent: f64,
}

fn third() -> f64 {
    1.0 / 3.0
}

/// `[energy.melting.casting] grain_size`: d = a + b/(Q √(−∂T/∂t)).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GrainSize {
    /// The size a that no cooling rate goes below, set by the number of
    /// particles that start a grain (m).
    pub smallest: f64,
    /// The factor b (m K √(K/s)).
    pub growth: f64,
    /// The growth restriction Q (K); without it (T_m − T_l)(1 − k) of a path
    /// `lever` or `scheil`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restriction: Option<f64>,
}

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
    /// The spacing of the secondary dendrite arms over the local
    /// solidification time: field `dendrite_arm_spacing`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dendrite_arm_spacing: Option<ArmSpacing>,
    /// The mean grain size over the cooling rate and the solute: field
    /// `grain_size`. The melt has to start a tenth of the freezing range
    /// above its liquidus or higher.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub grain_size: Option<GrainSize>,
    /// Whether to keep the index of Clyne and Davies for hot tears: field
    /// `hot_tear_index`.
    pub hot_tear_index: bool,
}

impl Default for CastingSection {
    fn default() -> Self {
        Self {
            niyama_at: 0.1,
            feeding_limit: 0.3,
            dendrite_arm_spacing: None,
            grain_size: None,
            hot_tear_index: false,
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
            && self
                .dendrite_arm_spacing
                .is_none_or(|x| x.coefficient > 0.0 && x.exponent > 0.0 && x.exponent <= 1.0)
            && self.grain_size.is_none_or(|x| {
                x.smallest >= 0.0 && x.growth >= 0.0 && x.restriction.is_none_or(|q| q > 0.0)
            })
    }

    /// How many of [`FIELDS`] there are.
    pub fn fields(&self) -> usize {
        let more =
            self.dendrite_arm_spacing.is_some() || self.grain_size.is_some() || self.hot_tear_index;
        if more { FIELDS.len() } else { SOUNDNESS }
    }

    /// Whether the grain size takes its restriction from the freezing path.
    pub(crate) fn needs_path(&self) -> bool {
        self.grain_size.is_some_and(|x| x.restriction.is_none())
    }
}

/// The growth restriction Q of an alloy with the liquidus `liquidus` (K).
fn restriction(m: &Model, liquidus: f64) -> Option<f64> {
    match m.path {
        Path::Lever(tm, k) | Path::Scheil(tm, k) => Some((tm - liquidus) * (1.0 - k)),
        _ => None,
    }
}

/// The record of one cell: the fields, and what they need on the way.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Record {
    out: [f64; 7],
    /// The times at which it left the liquidus and came to the upper end of
    /// the range of the cooling rate, G at the criterion temperature; the
    /// times at which it had 60 and 10 % of melt and at which the melt came
    /// near its liquidus.
    way: [f64; 7],
}

const BLANK: Record = Record {
    out: [NONE; 7],
    way: [NONE; 7],
};

/// The places of `Record::way` (one is free: the fields travel in pairs).
const FROM: usize = 0;
const UPPER: usize = 2;
const SLOPE: usize = 3;
const OPEN: usize = 4;
const CLOSING: usize = 5;
const NEAR: usize = 6;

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
        range: &dyn Fn(usize, &Model) -> [f64; 2],
    ) {
        self.undo.clear();
        for &c in melting {
            let j = c as usize;
            let Some(m) = model(j) else { continue };
            let [solidus, liquidus] = range(j, m);
            let ([t, told], [f, fold]) = ([s.t[0][j], s.t[1][j]], [s.f[0][j], s.f[1][j]]);
            // the moment the cell came down to `at` within the step
            let falls = |at: f64| told > at && t <= at;
            let when = |at: f64| s.time - s.dt * (at - t) / (told - t);
            let mut r = self.cells[j];
            // the melt on its way to the liquidus
            let near = liquidus + ABOVE_LIQUIDUS * (liquidus - solidus);
            let near = if falls(near) {
                when(near)
            } else if t > near || (f >= 1.0 && fold < 1.0) {
                NONE
            } else {
                r.way[NEAR]
            };
            if f >= 1.0 {
                r = BLANK;
                r.way[NEAR] = near;
            } else if fold >= 1.0 || r.way[FROM] < 0.0 {
                r = BLANK;
                r.way[NEAR] = near;
                r.way[FROM] = if falls(liquidus) {
                    when(liquidus)
                } else {
                    s.time
                };
                let q = |g: &GrainSize| g.restriction.or_else(|| restriction(m, liquidus));
                if let Some((g, q)) = self.settings.grain_size.and_then(|g| Some((g, q(&g)?)))
                    && near >= 0.0
                    && falls(liquidus)
                    && q > 0.0
                {
                    // (up to the start of this step, where all was still
                    // melt: the latent heat of the step bends its cooling)
                    let from = liquidus + ABOVE_LIQUIDUS * (liquidus - solidus);
                    let rate = if told < from {
                        (from - told) / (s.time - s.dt - near)
                    } else {
                        ABOVE_LIQUIDUS * (liquidus - solidus) / (r.way[FROM] - near)
                    };
                    r.out[5] = g.smallest + g.growth / (q * rate.sqrt());
                }
            }
            if self.settings.hot_tear_index {
                // the moment the cell came down to the liquid fraction `x`
                let passed = |x: f64| fold > x && f <= x;
                let at = |x: f64| s.time - s.dt * (x - f) / (fold - f);
                let [open, closing, locked] = TEAR;
                if passed(open) {
                    r.way[OPEN] = at(open);
                }
                if passed(closing) {
                    r.way[CLOSING] = at(closing);
                }
                if f > locked {
                    r.out[6] = NONE;
                } else if passed(locked) && r.way[OPEN] >= 0.0 && r.way[CLOSING] > r.way[OPEN] {
                    r.out[6] = (at(locked) - r.way[CLOSING]) / (r.way[CLOSING] - r.way[OPEN]);
                }
            }
            // T* ± half of its height above the solidus
            let high = self.settings.niyama_at * (liquidus - solidus);
            let at = |x: f64| solidus + x * high;
            if high > 0.0 {
                if falls(at(UP)) {
                    r.way[UPPER] = when(at(UP));
                }
                if falls(at(1.0)) {
                    let g = self.geo.slope(j, s.t[0], &|_| true);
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
                let cp = m.cp.at(solidus);
                let part = latent / (latent + cp * (solidus - t).max(0.0));
                r.out[0] = s.time - s.dt * (1.0 - part);
                r.out[1] = r.out[0] - r.way[FROM];
                if let Some(x) = self.settings.dendrite_arm_spacing {
                    r.out[4] = x.coefficient * r.out[1].max(0.0).powf(x.exponent);
                }
            } else if f > 0.0 {
                r.out[0] = NONE;
                r.out[1] = NONE;
                r.out[4] = NONE;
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

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::materials::Curve;
    use crate::melting::Path;

    /// A row of `n` cells of 1 m, all of one metal.
    pub(crate) fn row(n: usize) -> Geometry {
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
            solute: None,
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
            k.advance(&s, &cells, &|_| Some(&m), &|_, m| [m.solidus, m.liquidus]);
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

    /// The structure of a cell by hand: a metal whose cooling
    /// passes every mark at a known time.
    #[test]
    fn a_cell_gets_its_arms_its_grains_and_its_hot_tear_index() {
        let mut m = model();
        m.path = Path::Scheil(1000.0, 0.25);
        let mut k = casting(1);
        k.settings.dendrite_arm_spacing = Some(ArmSpacing {
            coefficient: 1.0e-5,
            exponent: 0.5,
        });
        k.settings.grain_size = Some(GrainSize {
            smallest: 1.0e-4,
            growth: 0.03,
            restriction: None,
        });
        k.settings.hot_tear_index = true;
        assert_eq!(k.settings.fields(), 7);
        // (T, f) every 2 s
        let way = [
            (930.0, 1.0),
            (915.0, 1.0),
            (905.0, 1.0),
            (895.0, 0.8),
            (880.0, 0.4),
            (850.0, 0.2),
            (820.0, 0.0),
        ];
        for (i, w) in way.windows(2).enumerate() {
            let s = Step {
                t: [&[w[1].0], &[w[0].0]],
                f: [&[w[1].1], &[w[0].1]],
                time: 2.0 * (i + 1) as f64,
                dt: 2.0,
            };
            k.advance(&s, &[0], &|_| Some(&m), &|_, m| [m.solidus, m.liquidus]);
        }
        let r = k.cells[0];
        // 910 K after 3 s, 900 K after 5 s: 5 K/s; Q = 100 x 0.75 K
        let d = 1.0e-4 + 0.03 / (75.0 * 5.0_f64.sqrt());
        assert!((r.out[5] - d).abs() < 1e-15, "{r:?}");
        // 60 % after 7 s, 10 % after 11 s, 1 % after 11.9 s
        assert!((r.out[6] - 0.9 / 4.0).abs() < 1e-12, "{r:?}");
        assert!((r.out[4] - 1.0e-5 * r.out[1].sqrt()).abs() < 1e-18 && r.out[1] > 6.0);
        // it melts again
        let s = Step {
            t: [&[905.0], &[820.0]],
            f: [&[1.0], &[0.0]],
            time: 14.0,
            dt: 2.0,
        };
        k.advance(&s, &[0], &|_| Some(&m), &|_, m| [m.solidus, m.liquidus]);
        assert_eq!(k.cells[0], BLANK);
    }
}
