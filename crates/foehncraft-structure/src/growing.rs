//! The stress of a part that solidifies (step 41, stage R1).
//!
//! A part that freezes grows: the material that is solid at the end was not
//! solid all at once. Every layer starts without stress at the temperature
//! where it froze, on a body that has already shrunk, and the differences
//! that build up while everything cools to the same temperature stay in the
//! part as its residual stress. One linear analysis between a hot and a cold
//! state cannot give them. The march here goes through the cooling in steps
//! of time with the temperature given at the nodes:
//!
//! - **Liquid points carry no stress.** An integration point above the
//!   `solidus` of its material has the stress zero and a small stiffness
//!   (`liquid_stiffness` times that of the solid), which only moves the
//!   nodes of the liquid along with the solid.
//! - **A point starts at its own state.** When the temperature of a point
//!   falls through the solidus within a step, the strain at that moment
//!   (linear within the step) becomes its stress-free state; from there on
//!   its mechanical strain is ε − ε₀ − α (T − T_s) − ε_p. A point that melts
//!   again forgets its history.
//! - **Plastic flow** after von Mises with a yield stress that depends on
//!   the temperature and grows with the plastic strain, σ_y(T) + H ε̄_p,
//!   implicit in every step (radial return, Simo & Hughes 1998, box 3.2)
//!   with its consistent tangent.
//!
//! For a moulding (stage R2) three things more:
//!
//! - **The melt has its pressure.** A liquid point has the stress −p of the
//!   melt pressure given at the nodes, which loads the solid layers and the
//!   supports that hold the part in its mould.
//! - **A point is born under that pressure.** A point that sets starts
//!   from the stress −p_s of the melt at that moment and not from zero:
//!   σ = −p_s I + C : (ε − ε₀ − α (T − T_s) − ε_p). That is the frozen-in
//!   pressure (Baaijens, Rheologica Acta 30 (1991) 284; Jansen & Titomanlio,
//!   Polymer Engineering and Science 36 (1996) 2029).
//! - **The stress can relax.** With a relaxation time λ(T) the deviator of
//!   the stress decays as exp(−Δt/λ) in a step (one Maxwell element); the
//!   strain it gives up is kept with the plastic strain.
//!
//! For a casting (stage R3) two things more:
//!
//! - **The hot metal creeps** ([`Creep`]): its stress follows from how fast it
//!   is strained, not from how far. Creep and plastic flow act together,
//!   implicit in every step.
//! - **Only plastic flow hardens**, with a modulus that may depend on the
//!   temperature. What a metal creeps while it is hot, it has forgotten when
//!   it is cold.
//!
//! The supports can change within a march ([`March::set_supports`]): the mould
//! lets go of the part.
//!
//! Small strains, quasi-static, no loads but the temperature, the melt
//! pressure and the supports. Every step is solved by Newton's method; the linear systems go
//! to the direct factorisation or, above [`DIRECT_LIMIT`] unknowns, to
//! conjugate gradients ([`crate::iterative`]).
//!
//! Exact check: the slab that solidifies from its surface with an ideally
//! plastic yield stress that falls to zero at the melting point (Weiner &
//! Boley, J. Mech. Phys. Solids 11 (1963) 145).

#![allow(clippy::needless_range_loop)] // index loops over tensor components read as the formulas

use crate::model::{DOFS, Model};
use crate::solid::{self, Kind, SolidProps};
use crate::sparse::{SymCsc, dot};
use crate::{Error, codes};

/// Unknowns up to which the direct solver is taken by default.
pub const DIRECT_LIMIT: usize = 6000;

/// A property as a table over the temperature: linear between its points,
/// constant outside them.
#[derive(Debug, Clone, PartialEq)]
pub struct Table(Vec<[f64; 2]>);

impl Table {
    /// A table of points [T, value] with increasing T; `None` when it is
    /// empty, not increasing or not finite.
    pub fn new(points: Vec<[f64; 2]>) -> Option<Self> {
        let ok = !points.is_empty()
            && points.iter().flatten().all(|v| v.is_finite())
            && points.windows(2).all(|w| w[1][0] > w[0][0]);
        ok.then_some(Self(points))
    }

    /// One value at every temperature.
    pub fn constant(value: f64) -> Self {
        Self(vec![[0.0, value]])
    }

    /// The value at `t`.
    pub fn at(&self, t: f64) -> f64 {
        let k = self.0.partition_point(|p| p[0] <= t);
        if k == 0 {
            return self.0[0][1];
        }
        let Some(b) = self.0.get(k) else {
            return self.0[k - 1][1];
        };
        let a = self.0[k - 1];
        a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0])
    }

    /// The values of the points.
    pub fn values(&self) -> impl Iterator<Item = f64> + '_ {
        self.0.iter().map(|p| p[1])
    }
}

/// The law of a solid that grows.
#[derive(Debug, Clone, PartialEq)]
pub struct Law {
    /// Young's modulus over T (Pa).
    pub young: Table,
    /// Poisson's ratio.
    pub poisson: f64,
    /// Linear expansion coefficient α (1/K) over T, the mean one from the
    /// solidus to T.
    pub expansion: Table,
    /// Yield stress over T (Pa); `None`: elastic.
    pub yield_stress: Option<Table>,
    /// Hardening modulus H over T (Pa).
    pub hardening: Table,
    /// Above this temperature the material is liquid (K); `None`: solid from
    /// the start, without stress at the first temperature.
    pub solidus: Option<f64>,
    /// Relaxation time of the stress deviator over T (s); `None`: none.
    pub relaxation: Option<Table>,
    /// Creep; `None`: none.
    pub creep: Option<Creep>,
    /// One law for hardening and creep in place of `yield_stress`,
    /// `hardening` and `creep`; `None`: those.
    pub ludwik: Option<Ludwik>,
}

/// The creep of a metal (step 41, stage R3): the rate of the creep strain
/// over the von Mises stress σ and the temperature,
/// A exp(−Q/(R T)) f(σ/σ₀)ⁿ, with f(x) = x (Norton) or f(x) = sinh x
/// (Garofalo).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Creep {
    /// A (1/s).
    pub rate: f64,
    /// σ₀ (Pa).
    pub stress: f64,
    /// n.
    pub exponent: f64,
    /// Q/R (K).
    pub activation: f64,
    /// f is the hyperbolic sine.
    pub sinh: bool,
}

impl Creep {
    /// The rate of the equivalent creep strain (1/s) at the stress `q` (Pa)
    /// and the temperature `t` (K), and its change with the stress.
    pub fn at(&self, q: f64, t: f64) -> (f64, f64) {
        if q <= 0.0 {
            return (0.0, 0.0);
        }
        let x = q / self.stress;
        let (f, slope) = if self.sinh {
            (x.sinh(), x.cosh())
        } else {
            (x, 1.0)
        };
        let e = self.rate * (-self.activation / t).exp() * f.powf(self.exponent);
        (e, self.exponent * e * slope / (f * self.stress))
    }
}

/// The law of Ludwik with the rate (step 41, stage R3): a metal that flows
/// has the von Mises stress σ = K(T) ε̄ⁿ⁽ᵀ⁾ (ε̄̇/(1/s))ᵐ⁽ᵀ⁾ over its plastic
/// strain and the rate of it. Cold it hardens and does not mind the rate,
/// hot it is the other way round. Below the stress at `least_rate` it is
/// elastic.
#[derive(Debug, Clone, PartialEq)]
pub struct Ludwik {
    /// K over T (Pa).
    pub consistency: Table,
    /// n over T.
    pub hardening: Table,
    /// m over T.
    pub rate: Table,
    /// The least rate (1/s): slower flow has the stress at this one.
    pub least_rate: f64,
    /// The least plastic strain in the law.
    pub least_strain: f64,
}

impl Ludwik {
    /// The stress (Pa) after more plastic strain `d` in the time `dt` from
    /// the strain `old` at the temperature `t`, and its change with `d`.
    pub fn at(&self, old: f64, d: f64, dt: f64, t: f64) -> (f64, f64) {
        let (n, m) = (self.hardening.at(t), self.rate.at(t));
        let strain = (old + d).max(self.least_strain);
        let rate = if dt > 0.0 { d / dt } else { 0.0 };
        let q = self.consistency.at(t) * strain.powf(n) * rate.max(self.least_rate).powf(m);
        let hardens = if old + d > self.least_strain {
            n / strain
        } else {
            0.0
        };
        let faster = if rate > self.least_rate { m / d } else { 0.0 };
        (q, q * (hardens + faster))
    }
}

/// Which linear solver a march takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum LinearSolver {
    /// Direct up to [`DIRECT_LIMIT`] unknowns, iterative above.
    #[default]
    Auto,
    /// LDLᵀ factorisation.
    Direct,
    /// Conjugate gradients with an incomplete Cholesky factor.
    Iterative,
}

/// The settings of a march.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Stiffness of the liquid over that of the solid.
    pub liquid_stiffness: f64,
    /// ‖out-of-balance forces‖ over ‖element forces‖ at the end of a step
    /// (the element forces at least those of an elastic strain of 10⁻⁶, so
    /// that a part without stress counts as balanced).
    pub tolerance: f64,
    /// Most Newton iterations of a step.
    pub max_iterations: usize,
    /// The linear solver.
    pub solver: LinearSolver,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            liquid_stiffness: 1e-6,
            tolerance: 1e-6,
            max_iterations: 40,
            solver: LinearSolver::Auto,
        }
    }
}

/// At a node: the stress (Voigt), the equivalent plastic strain and the
/// solid share.
pub type NodeState = ([f64; 6], f64, f64);

/// The state of an integration point.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point {
    /// It carries stress (it is below the solidus).
    pub solid: bool,
    /// The temperature (K).
    pub temperature: f64,
    /// The stress-free temperature (K).
    pub start: f64,
    /// The total strain at the stress-free state (Voigt, engineering
    /// shears).
    pub origin: [f64; 6],
    /// The plastic strain (Voigt, engineering shears).
    pub plastic: [f64; 6],
    /// The equivalent plastic strain.
    pub equivalent: f64,
    /// The stress (Pa; Voigt order xx, yy, zz, xy, yz, zx).
    pub stress: [f64; 6],
    /// The pressure of the melt when the point set (Pa): its stress starts
    /// from −`born`.
    pub born: f64,
}

/// What acts on a point in a step besides its strain and temperature.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Load {
    /// The melt pressure at the point at the start of the step (Pa).
    pub p0: f64,
    /// The melt pressure at its end (Pa).
    pub p1: f64,
    /// The length of the step (s); 0: no relaxation.
    pub dt: f64,
    /// What decides in place of the solidus whether the point is solid: a
    /// number at the start and at the end of the step, above 0 for solid
    /// (the crystallinity above its threshold, say).
    pub set: Option<[f64; 2]>,
}

/// What a step took.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Step {
    /// Newton iterations.
    pub iterations: usize,
    /// Iterations of the linear solver over all of them (0: direct).
    pub linear: usize,
    /// Out-of-balance forces over the element forces at the end.
    pub residual: f64,
}

/// The integration points of the march: two along each axis of a
/// hexahedron, four of a tetrahedron. The strain of these elements is
/// linear along an axis. With a third point a stress pattern exists that
/// no node feels, and where the first layer of a cooled surface freezes
/// within one element it grew to nine times the yield stress.
pub fn rule(kind: Kind) -> Vec<([f64; 3], f64)> {
    match kind {
        Kind::Hex20 => {
            let g = 1.0 / 3.0f64.sqrt();
            (0..8)
                .map(|i| ([0, 1, 2].map(|d| if i >> d & 1 == 1 { g } else { -g }), 1.0))
                .collect()
        }
        Kind::Tet10 => {
            let (a, b) = (0.138_196_601_125_010_5, 0.585_410_196_624_968_5);
            [[a, a, a], [b, a, a], [a, b, a], [a, a, b]]
                .map(|x| (x, 1.0 / 24.0))
                .to_vec()
        }
    }
}

/// The elastic moduli K and G at a temperature.
fn moduli(law: &Law, t: f64) -> (f64, f64) {
    let e = law.young.at(t);
    (
        e / (3.0 * (1.0 - 2.0 * law.poisson)),
        e / (2.0 * (1.0 + law.poisson)),
    )
}

/// Where creep and plastic flow leave the von Mises stress.
struct Flow {
    /// The stress (Pa).
    stress: f64,
    /// Its change with the stress without either.
    slope: f64,
    /// The plastic strain of the step, without the creep.
    plastic: f64,
}

/// The von Mises stress after a step `dt` at the temperature `t` that would
/// end at the stress `trial` without creep and plastic flow, with the shear
/// modulus `g`; `None` when neither happens. It solves
/// q + 3 G (Δt ε̇(q) + ⟨q − σ_y⟩/H) = q_trial.
fn flow(law: &Law, equivalent: f64, t: f64, g: f64, trial: f64, dt: f64) -> Option<Flow> {
    if trial <= 0.0 {
        return None;
    }
    if let Some(l) = &law.ludwik {
        // the plastic strain d with σ(d) = q_trial − 3 G d: the left side
        // grows with d, the right one falls
        if trial <= l.at(equivalent, 0.0, dt, t).0 {
            return None;
        }
        let (mut low, mut high, mut d) = (0.0, trial / (3.0 * g), 0.0);
        for i in 0..200 {
            let (q, slope) = l.at(equivalent, d, dt, t);
            let over = trial - 3.0 * g * d - q;
            if over > 0.0 {
                low = d;
            } else {
                high = d;
            }
            let next = d + over / (3.0 * g + slope);
            let next = if i > 0 && next > low && next < high {
                next
            } else {
                0.5 * (low + high)
            };
            let done = (next - d).abs() <= 1e-14 * trial / (3.0 * g) || high - low <= 1e-15 * high;
            d = next;
            if done {
                break;
            }
        }
        let slope = l.at(equivalent, d, dt, t).1;
        return Some(Flow {
            stress: trial - 3.0 * g * d,
            slope: slope / (3.0 * g + slope),
            plastic: d,
        });
    }
    let hardening = law.hardening.at(t);
    let limit = (law.yield_stress.as_ref()).map_or(f64::INFINITY, |y| {
        (y.at(t) + hardening * equivalent).max(0.0)
    });
    let creep = law.creep.as_ref().filter(|_| dt > 0.0);
    let Some(creep) = creep else {
        // plastic flow alone, in closed form
        return (trial > limit).then(|| {
            let plastic = (trial - limit) / (3.0 * g + hardening);
            Flow {
                stress: trial - 3.0 * g * plastic,
                slope: hardening / (3.0 * g + hardening),
                plastic,
            }
        });
    };
    // the root of a function that grows with q: Newton's method within the
    // bounds that its sign gives
    let root = |more: f64| {
        let (mut low, mut high) = (0.0, trial);
        let mut q = trial.min(limit);
        for _ in 0..200 {
            let (e, slope) = creep.at(q, t);
            let over = q + 3.0 * g * (dt * e + more * (q - limit).max(0.0)) - trial;
            if over > 0.0 {
                high = q;
            } else {
                low = q;
            }
            let grown = 1.0 + 3.0 * g * (dt * slope + if q > limit { more } else { 0.0 });
            let next = q - over / grown;
            let next = if next > low && next < high {
                next
            } else {
                0.5 * (low + high)
            };
            if (next - q).abs() <= 1e-14 * trial || high - low <= 1e-14 * trial {
                return next;
            }
            q = next;
        }
        q
    };
    let q = root(0.0);
    let bend = |q: f64, more: f64| 1.0 / (1.0 + 3.0 * g * (dt * creep.at(q, t).1 + more));
    if q <= limit {
        return Some(Flow {
            stress: q,
            slope: bend(q, 0.0),
            plastic: 0.0,
        });
    }
    if hardening <= 0.0 {
        let plastic = (trial - limit) / (3.0 * g) - dt * creep.at(limit, t).0;
        return Some(Flow {
            stress: limit,
            slope: 0.0,
            plastic,
        });
    }
    let q = root(1.0 / hardening);
    Some(Flow {
        stress: q,
        slope: bend(q, 1.0 / hardening),
        plastic: (q - limit).max(0.0) / hardening,
    })
}

/// Moves a point from `old` (at the strain `eps0`) to the strain `eps1` and
/// the temperature `t`: the new state and the tangent ∂σ/∂ε.
pub fn update(
    law: &Law,
    old: &Point,
    eps0: &[f64; 6],
    eps1: &[f64; 6],
    t: f64,
    liquid_stiffness: f64,
) -> (Point, [[f64; 6]; 6]) {
    update_loaded(law, old, eps0, eps1, t, liquid_stiffness, Load::default())
}

/// [`update`] with the melt pressure and the length of the step.
pub fn update_loaded(
    law: &Law,
    old: &Point,
    eps0: &[f64; 6],
    eps1: &[f64; 6],
    t: f64,
    liquid_stiffness: f64,
    load: Load,
) -> (Point, [[f64; 6]; 6]) {
    let mut p = *old;
    p.temperature = t;
    // the part of the step after the point froze: its strain counts, and
    // so ∂(mechanical strain)/∂ε is this share
    let mut share = 1.0;
    // above 0 for solid, at the start and at the end of the step
    let criterion = load
        .set
        .or_else(|| law.solidus.map(|ts| [ts - old.temperature, ts - t]));
    if let Some([s0, s1]) = criterion {
        if s1 <= 0.0 {
            let e = SolidProps {
                young: law.young.at(law.solidus.unwrap_or(t)) * liquid_stiffness,
                poisson: law.poisson,
                density: 0.0,
            };
            // the melt: its pressure, and no memory
            let mut stress = [0.0; 6];
            stress[..3].fill(-load.p1);
            return (
                Point {
                    temperature: t,
                    stress,
                    ..Point::default()
                },
                solid::elasticity(&e),
            );
        }
        if !old.solid {
            let from = old.temperature;
            // (a point that starts solid is solid at once)
            let when = if s0 < 0.0 { -s0 / (s1 - s0) } else { 0.0 };
            share = 1.0 - when;
            p = Point {
                solid: true,
                temperature: t,
                start: from + when * (t - from),
                origin: std::array::from_fn(|i| eps0[i] + when * (eps1[i] - eps0[i])),
                born: load.p0 + when * (load.p1 - load.p0),
                ..Point::default()
            };
        }
    }
    let (k, g) = moduli(law, t);
    let thermal = law.expansion.at(t) * (t - p.start);
    let mut e: [f64; 6] = std::array::from_fn(|i| eps1[i] - p.origin[i] - p.plastic[i]);
    for x in &mut e[..3] {
        *x -= thermal;
    }
    let vol = e[0] + e[1] + e[2];
    // the trial deviator
    let mut s: [f64; 6] = std::array::from_fn(|i| {
        if i < 3 {
            2.0 * g * (e[i] - vol / 3.0)
        } else {
            g * e[i]
        }
    });
    let len =
        (s[0] * s[0] + s[1] * s[1] + s[2] * s[2] + 2.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]))
            .sqrt();
    let (mut beta, mut gamma, mut n) = (1.0, 0.0, [0.0; 6]);
    // relaxation: the deviator decays over the solid part of the step, and
    // the strain it gives up joins the plastic strain
    let mut len = len;
    if let Some(time) = &law.relaxation
        && load.dt > 0.0
    {
        let keep = (-share * load.dt / time.at(t).max(f64::MIN_POSITIVE)).exp();
        for i in 0..6 {
            let shear = if i < 3 { 1.0 } else { 2.0 };
            p.plastic[i] += shear * (1.0 - keep) * s[i] / (2.0 * g);
            s[i] *= keep;
        }
        len *= keep;
        beta = keep;
    }
    let q = 1.5f64.sqrt() * len;
    if let Some(flow) = flow(law, p.equivalent, t, g, q, share * load.dt) {
        // the stress goes back along the deviator
        let (kept, back) = (beta, flow.stress / q);
        beta = kept * back;
        n = s.map(|x| x / len);
        let strain = (q - flow.stress) / (3.0 * g);
        for i in 0..6 {
            let shear = if i < 3 { 1.0 } else { 2.0 };
            p.plastic[i] += shear * 1.5 * strain * s[i] / q;
            s[i] *= back;
        }
        p.equivalent += flow.plastic;
        gamma = 2.0 * g * kept * (flow.slope - back);
    }
    for (i, x) in s.iter().enumerate() {
        p.stress[i] = x + if i < 3 { k * vol - p.born } else { 0.0 };
    }
    let mut d = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            let mut x = gamma * n[i] * n[j];
            if i < 3 && j < 3 {
                x += k - 2.0 * g * beta / 3.0;
            }
            if i == j {
                x += if i < 3 { 2.0 * g * beta } else { g * beta };
            }
            d[i][j] = share * x;
        }
    }
    (p, d)
}

/// The global matrix with the place of every entry of the element blocks.
struct Matrix {
    a: SymCsc,
    /// Per element: the place in `a.vals` of its upper pairs (row ≤ column)
    /// and the factor of the entry; `usize::MAX` for a fixed unknown.
    place: Vec<Vec<(usize, f64)>>,
}

impl Matrix {
    fn new(n: usize, dofs: &[Vec<Option<usize>>]) -> Self {
        let mut cols: Vec<Vec<usize>> = (0..n).map(|j| vec![j]).collect();
        for d in dofs {
            for &i in d.iter().flatten() {
                for &j in d.iter().flatten() {
                    if i < j {
                        cols[j].push(i);
                    }
                }
            }
            // (kept short: an unknown belongs to several elements)
            for &j in d.iter().flatten() {
                if cols[j].len() > 4000 {
                    cols[j].sort_unstable();
                    cols[j].dedup();
                }
            }
        }
        let mut colptr = Vec::with_capacity(n + 1);
        let mut rowidx = Vec::new();
        colptr.push(0);
        for c in &mut cols {
            c.sort_unstable();
            c.dedup();
            rowidx.extend_from_slice(c);
            colptr.push(rowidx.len());
        }
        let place = dofs
            .iter()
            .map(|d| {
                let mut v = Vec::with_capacity(d.len() * (d.len() + 1) / 2);
                for a in 0..d.len() {
                    for c in a..d.len() {
                        let (Some(i), Some(j)) = (d[a], d[c]) else {
                            v.push((usize::MAX, 0.0));
                            continue;
                        };
                        let (r, k) = (i.min(j), i.max(j));
                        let col = &rowidx[colptr[k]..colptr[k + 1]];
                        let at = col.binary_search(&r).unwrap_or(0) + colptr[k];
                        // two unknowns of the element on one global unknown
                        // stand for both of their pairs
                        v.push((at, if a != c && i == j { 2.0 } else { 1.0 }));
                    }
                }
                v
            })
            .collect();
        let vals = vec![0.0; rowidx.len()];
        Self {
            a: SymCsc {
                n,
                colptr,
                rowidx,
                vals,
            },
            place,
        }
    }

    fn add(&mut self, e: usize, k: &[f64], nd: usize) {
        let mut at = self.place[e].iter();
        for a in 0..nd {
            for c in a..nd {
                if let Some(&(p, w)) = at.next()
                    && p != usize::MAX
                {
                    self.a.vals[p] += w * k[a * nd + c];
                }
            }
        }
    }
}

/// A march through the cooling of a part.
pub struct March<'a> {
    model: &'a Model,
    laws: &'a [Law],
    settings: Settings,
    /// Free index of every unknown of the model.
    map: Vec<Option<usize>>,
    dofs: Vec<Vec<Option<usize>>>,
    matrix: Matrix,
    direct: bool,
    /// The least element forces that the balance is measured with.
    least: f64,
    /// The integration points of every element.
    pub points: Vec<Vec<Point>>,
    /// The displacements of every unknown of the model.
    pub u: Vec<f64>,
    /// The strain of every point at the last step.
    strain: Vec<Vec<[f64; 6]>>,
    /// The unknowns that move together.
    ties: Vec<Vec<usize>>,
    /// The melt pressure at the nodes at the last step and in this one
    /// (Pa), and the length of this step (s).
    pressure: Vec<f64>,
    target: Vec<f64>,
    dt: f64,
    /// What decides whether a point is solid, in place of the solidus: per
    /// node at the last step and in this one (above 0 for solid).
    set: Option<(Vec<f64>, Vec<f64>)>,
    /// A melt pressure was given: an element sets as a whole.
    whole: bool,
    /// The displacement of every node when its material set.
    at_set: Vec<Option<[f64; 3]>>,
}

/// The free index of every unknown of `model` with the supports `fixed`
/// and the tied groups `ties`, the unknowns of every element, and their
/// count.
#[allow(clippy::type_complexity)]
fn layout(
    model: &Model,
    ties: &[Vec<usize>],
    fixed: &[bool],
) -> (Vec<Option<usize>>, Vec<Vec<Option<usize>>>, usize) {
    let mut used = vec![false; model.dofs()];
    for e in &model.solids {
        for &n in e.used() {
            used[DOFS * n..DOFS * n + 3].fill(true);
        }
    }
    let mut leader: Vec<usize> = (0..model.dofs()).collect();
    for g in ties {
        let root = |l: &[usize], mut d: usize| {
            while l[d] != d {
                d = l[d];
            }
            d
        };
        for w in g.windows(2) {
            let (a, b) = (root(&leader, w[0]), root(&leader, w[1]));
            leader[a.max(b)] = a.min(b);
        }
    }
    for d in 0..leader.len() {
        // (a leader has the smaller index: it is resolved already)
        leader[d] = leader[leader[d]];
    }
    let mut held = vec![false; model.dofs()];
    for d in 0..held.len() {
        if fixed[d] {
            held[leader[d]] = true;
        }
    }
    let mut map: Vec<Option<usize>> = vec![None; model.dofs()];
    let mut n = 0;
    for d in 0..map.len() {
        if used[d] && !held[leader[d]] {
            if map[leader[d]].is_none() {
                map[leader[d]] = Some(n);
                n += 1;
            }
            map[d] = map[leader[d]];
        }
    }
    let dofs = model
        .solids
        .iter()
        .map(|e| {
            e.used()
                .iter()
                .flat_map(|&n| (0..3).map(move |d| DOFS * n + d))
                .map(|d| map[d])
                .collect()
        })
        .collect();
    (map, dofs, n)
}

impl<'a> March<'a> {
    /// A march of the solids of `model` with one law per material of the
    /// solids, from the temperatures `t` of the nodes. The unknowns of each
    /// group of `ties` move together (a surface that stays plane).
    pub fn new(
        model: &'a Model,
        laws: &'a [Law],
        ties: &[Vec<usize>],
        t: &[f64],
        settings: Settings,
    ) -> Result<Self, Error> {
        let bad = |m: &str| Error::new(codes::CASE, m.into());
        if model.solids.is_empty() || !model.beams.is_empty() || !model.shells.is_empty() {
            return Err(bad(
                "[solidification] takes solids only: no beams and no plates",
            ));
        }
        if !(model.springs.is_empty()
            && model.face_loads.is_empty()
            && model.solid_thermal.is_empty()
            && model.prescribed.is_empty()
            && model.forces.iter().all(|f| *f == 0.0))
        {
            return Err(bad(
                "[solidification] takes the temperature and rigid supports only: no springs, \
                 loads, pressures or other temperatures",
            ));
        }
        if laws.len() != model.solid_props.len() || t.len() != model.nodes.len() {
            return Err(bad("one law per material and one temperature per node"));
        }
        let (map, dofs, n) = layout(model, ties, &model.fixed);
        if n == 0 {
            return Err(bad("[solidification]: every unknown is fixed"));
        }
        let mut points = Vec::with_capacity(model.solids.len());
        for e in &model.solids {
            let law = &laws[e.props];
            points.push(
                rule(e.kind)
                    .iter()
                    .map(|&(x, _)| {
                        let (n, _) = solid::shape(e.kind, x);
                        let t0: f64 = e.used().iter().zip(&n).map(|(&k, n)| n * t[k]).sum();
                        Point {
                            solid: law.solidus.is_none_or(|ts| t0 < ts),
                            temperature: t0,
                            start: t0,
                            ..Point::default()
                        }
                    })
                    .collect::<Vec<_>>(),
            );
        }
        let mut least = 0.0;
        for (e, el) in model.solids.iter().enumerate() {
            let v = solid::volume(el.kind, &model.solid_coords(e))
                .map_err(|m| Error::new(codes::CASE, format!("element {e}: {m}")))?;
            let young = laws[el.props].young.values().fold(0.0, f64::max);
            least += (1e-6 * young * v.cbrt() * v.cbrt()).powi(2);
        }
        let strain = points.iter().map(|p| vec![[0.0; 6]; p.len()]).collect();
        let mut at_set = vec![None; model.nodes.len()];
        for (e, p) in model.solids.iter().zip(&points) {
            if p.iter().any(|p| p.solid) {
                for &n in e.used() {
                    at_set[n] = Some([0.0; 3]);
                }
            }
        }
        Ok(Self {
            model,
            laws,
            settings,
            direct: match settings.solver {
                LinearSolver::Auto => n <= DIRECT_LIMIT,
                LinearSolver::Direct => true,
                LinearSolver::Iterative => false,
            },
            matrix: Matrix::new(n, &dofs),
            map,
            dofs,
            least: least.sqrt(),
            points,
            u: vec![0.0; model.dofs()],
            strain,
            ties: ties.to_vec(),
            pressure: vec![0.0; model.nodes.len()],
            target: vec![0.0; model.nodes.len()],
            dt: 0.0,
            set: None,
            whole: false,
            at_set,
        })
    }

    /// Changes the supports: from now on the unknowns of `fixed` are held
    /// (one flag per unknown of the model) in place of the supports of the
    /// model. The state stays; an unknown that is held from now on stays
    /// where it is, one that is let go moves in the next step.
    pub fn set_supports(&mut self, fixed: &[bool]) -> Result<(), Error> {
        let bad = |m: &str| Error::new(codes::CASE, m.into());
        if fixed.len() != self.model.dofs() {
            return Err(bad("one support flag per unknown"));
        }
        let (map, dofs, n) = layout(self.model, &self.ties, fixed);
        if n == 0 {
            return Err(bad("[solidification]: every unknown is fixed"));
        }
        self.direct = match self.settings.solver {
            LinearSolver::Auto => n <= DIRECT_LIMIT,
            LinearSolver::Direct => true,
            LinearSolver::Iterative => false,
        };
        self.matrix = Matrix::new(n, &dofs);
        (self.map, self.dofs) = (map, dofs);
        Ok(())
    }

    /// The free unknowns.
    pub fn unknowns(&self) -> usize {
        self.matrix.a.n
    }

    /// True when the linear systems are factorised.
    pub fn is_direct(&self) -> bool {
        self.direct
    }

    /// The out-of-balance forces −f_int at the displacements `u` and the
    /// node temperatures `t`, the norm of the element forces, and the new
    /// states; with `tangent` the matrix too.
    #[allow(clippy::type_complexity)]
    fn evaluate(
        &mut self,
        u: &[f64],
        t: &[f64],
        tangent: bool,
    ) -> Result<(Vec<f64>, f64, Vec<Vec<(Point, [f64; 6])>>), Error> {
        if tangent {
            self.matrix.a.vals.fill(0.0);
        }
        let mut r = vec![0.0; self.matrix.a.n];
        let mut size = vec![0.0; self.matrix.a.n];
        let mut next = Vec::with_capacity(self.points.len());
        // Unknowns that an element with something solid in it reaches. The
        // rest lies in the melt, whose pressure differences its flow
        // balances, not this march: no force is left over there.
        let mut reached = vec![false; self.matrix.a.n];
        for (e, el) in self.model.solids.iter().enumerate() {
            let nodes = el.used();
            let (nn, nd) = (nodes.len(), 3 * nodes.len());
            let x = self.model.solid_coords(e);
            let law = &self.laws[el.props];
            let mut f = vec![0.0; nd];
            let mut k = vec![0.0; if tangent { nd * nd } else { 0 }];
            let points = rule(el.kind);
            let mut state = Vec::with_capacity(points.len());
            // The melt pressure, linear between the corners (a node on an
            // edge takes the mean of its two corners): the force that the
            // pressure differences inside the melt leave over is then taken
            // off exactly, see below.
            let (corners, edges): (usize, &[[usize; 2]]) = if nn == 10 {
                (4, &solid::TET_EDGES)
            } else {
                (8, &solid::HEX_EDGES)
            };
            let linear = |p: &[f64]| -> Vec<f64> {
                let mut l: Vec<f64> = nodes.iter().map(|&k| p[k]).collect();
                for (i, [a, b]) in edges.iter().enumerate() {
                    if corners + i < nn {
                        l[corners + i] = 0.5 * (l[*a] + l[*b]);
                    }
                }
                l
            };
            let (p0, p1) = (linear(&self.pressure), linear(&self.target));
            // Under a melt pressure an element sets as a whole, by the mean
            // over its points of what decides it. An element that is partly
            // solid has shapes that nothing solid resists, and the pressure
            // would push on them.
            let mut whole: Option<[f64; 2]> = None;
            if self.whole {
                let mut sum = [0.0; 2];
                let mut known = true;
                for (i, &(pt, _)) in points.iter().enumerate() {
                    let (n, _) = solid::shape(el.kind, pt);
                    let at = |v: &[f64]| -> f64 { (0..nn).map(|a| n[a] * v[nodes[a]]).sum() };
                    let c = match (&self.set, law.solidus) {
                        (Some((s0, s1)), _) => [at(s0), at(s1)],
                        (None, Some(ts)) => [ts - self.points[e][i].temperature, ts - at(t)],
                        (None, None) => {
                            known = false;
                            [0.0; 2]
                        }
                    };
                    sum[0] += c[0] / points.len() as f64;
                    sum[1] += c[1] / points.len() as f64;
                }
                if known {
                    whole = Some(sum);
                }
            }
            for (i, &(pt, w)) in points.iter().enumerate() {
                let (n, g, det) = solid::gradients(el.kind, &x, pt)
                    .map_err(|m| Error::new(codes::CASE, format!("element {e}: {m}")))?;
                let wd = w * det;
                let mut eps = [0.0; 6];
                let mut tp = 0.0;
                let mut load = Load {
                    dt: self.dt,
                    set: self.set.as_ref().map(|_| [0.0; 2]),
                    ..Load::default()
                };
                let pointwise = whole.is_none();
                for a in 0..nn {
                    if !pointwise {
                    } else if let (Some(v), Some((s0, s1))) = (load.set.as_mut(), self.set.as_ref())
                    {
                        v[0] += n[a] * s0[nodes[a]];
                        v[1] += n[a] * s1[nodes[a]];
                    }
                    tp += n[a] * t[nodes[a]];
                    load.p0 += n[a] * p0[a];
                    load.p1 += n[a] * p1[a];
                    let v: [f64; 3] = std::array::from_fn(|c| u[DOFS * nodes[a] + c]);
                    let g = g[a];
                    eps[0] += g[0] * v[0];
                    eps[1] += g[1] * v[1];
                    eps[2] += g[2] * v[2];
                    eps[3] += g[1] * v[0] + g[0] * v[1];
                    eps[4] += g[2] * v[1] + g[1] * v[2];
                    eps[5] += g[2] * v[0] + g[0] * v[2];
                }
                if whole.is_some() {
                    load.set = whole;
                }
                let (p, d) = update_loaded(
                    law,
                    &self.points[e][i],
                    &self.strain[e][i],
                    &eps,
                    tp,
                    self.settings.liquid_stiffness,
                    load,
                );
                let s = p.stress;
                if !p.solid {
                    // The melt presses on what is solid around it and on
                    // nothing else: ∫ ∇N (−p) = −∮ N p n + ∫ N ∇p, and the
                    // last term, which the flow of the melt balances, is
                    // taken off.
                    let mut slope = [0.0; 3];
                    for a in 0..nn {
                        for c in 0..3 {
                            slope[c] += g[a][c] * p1[a];
                        }
                    }
                    for a in 0..nn {
                        for c in 0..3 {
                            f[3 * a + c] -= wd * n[a] * slope[c];
                        }
                    }
                }
                for a in 0..nn {
                    let g = g[a];
                    f[3 * a] += wd * (g[0] * s[0] + g[1] * s[3] + g[2] * s[5]);
                    f[3 * a + 1] += wd * (g[1] * s[1] + g[0] * s[3] + g[2] * s[4]);
                    f[3 * a + 2] += wd * (g[2] * s[2] + g[1] * s[4] + g[0] * s[5]);
                }
                if tangent {
                    for b in 0..nn {
                        let bb = solid::b_node(g[b]);
                        let mut db = [[0.0; 3]; 6];
                        for (row, d) in db.iter_mut().zip(&d) {
                            for (c, v) in row.iter_mut().enumerate() {
                                *v = wd * (0..6).map(|l| d[l] * bb[l][c]).sum::<f64>();
                            }
                        }
                        for a in 0..=b {
                            let g = g[a];
                            for c in 0..3 {
                                let col = 3 * b + c;
                                k[3 * a * nd + col] +=
                                    g[0] * db[0][c] + g[1] * db[3][c] + g[2] * db[5][c];
                                k[(3 * a + 1) * nd + col] +=
                                    g[1] * db[1][c] + g[0] * db[3][c] + g[2] * db[4][c];
                                k[(3 * a + 2) * nd + col] +=
                                    g[2] * db[2][c] + g[1] * db[4][c] + g[0] * db[5][c];
                            }
                        }
                    }
                }
                state.push((p, eps));
            }
            let solid = state.iter().any(|(p, _): &(Point, [f64; 6])| p.solid);
            for (d, f) in self.dofs[e].iter().zip(&f) {
                if let Some(d) = d {
                    r[*d] -= f;
                    size[*d] += f.abs();
                    reached[*d] |= solid;
                }
            }
            if tangent {
                self.matrix.add(e, &k, nd);
            }
            next.push(state);
        }
        for (r, reached) in r.iter_mut().zip(&reached) {
            if !reached {
                *r = 0.0;
            }
        }
        Ok((r, dot(&size, &size).sqrt().max(self.least), next))
    }

    fn solve(&self, r: &[f64]) -> Result<(Vec<f64>, usize), Error> {
        let a = &self.matrix.a;
        let singular = |i: usize| {
            let d = self.map.iter().position(|m| *m == Some(i)).unwrap_or(0);
            Error::new(
                codes::SINGULAR,
                format!(
                    "the stiffness is singular at {}: the part is free to move there; add a \
                     support",
                    crate::analysis::dof_name(self.model, d)
                ),
            )
        };
        if self.direct {
            let f = crate::ldlt::Ldlt::factor(a, crate::analysis::PIVOT_TOL)
                .map_err(|z| singular(z.index))?;
            return Ok((f.solve(r), 0));
        }
        let m = crate::iterative::Incomplete::factor(a).ok_or_else(|| singular(0))?;
        match crate::iterative::solve(a, &m, r, 1e-6, 5000) {
            Ok((x, s)) => Ok((x, s.iterations)),
            Err(s) => Err(Error::new(
                codes::MARCH,
                format!(
                    "the linear solver stopped at a residual of {:.1e} after {} iterations: is \
                     the part held against every rigid motion? `solver = \"direct\"` names a \
                     free unknown",
                    s.residual, s.iterations
                ),
            )),
        }
    }

    /// Gives the next step what decides, in place of the solidus, whether a
    /// point is solid: one number per node, above 0 for solid (a
    /// crystallinity less its threshold, say). The first call also sets the
    /// state at the start of the march: the points where it is above 0 are
    /// solid and free of stress.
    pub fn set_criterion(&mut self, now: &[f64]) -> Result<(), Error> {
        if now.len() != self.model.nodes.len() {
            return Err(Error::new(codes::CASE, "one number per node".into()));
        }
        match self.set.as_mut() {
            Some((_, s1)) => s1.copy_from_slice(now),
            None => {
                for (e, el) in self.model.solids.iter().enumerate() {
                    for (p, (x, _)) in self.points[e].iter_mut().zip(rule(el.kind)) {
                        let (n, _) = solid::shape(el.kind, x);
                        let v: f64 = el.used().iter().zip(&n).map(|(&k, n)| n * now[k]).sum();
                        p.solid = v > 0.0;
                    }
                }
                self.set = Some((now.to_vec(), now.to_vec()));
            }
        }
        Ok(())
    }

    /// The melt pressure at the nodes at the start of the march (Pa; zero
    /// without this call).
    pub fn set_pressure(&mut self, p: &[f64]) {
        let n = self.pressure.len().min(p.len());
        self.pressure[..n].copy_from_slice(&p[..n]);
        self.whole = true;
    }

    /// One step to the node temperatures `t`.
    pub fn step(&mut self, t: &[f64]) -> Result<Step, Error> {
        let p = self.pressure.clone();
        self.step_with(t, &p, 0.0)
    }

    /// One step of `dt` seconds to the node temperatures `t` and the melt
    /// pressures `p` (Pa) at the nodes.
    pub fn step_with(&mut self, t: &[f64], p: &[f64], dt: f64) -> Result<Step, Error> {
        if p.len() != self.pressure.len() || dt.is_nan() || dt < 0.0 {
            return Err(Error::new(
                codes::CASE,
                "one pressure per node and a step that is not negative".into(),
            ));
        }
        self.target.copy_from_slice(p);
        self.whole |= p.iter().any(|v| *v != 0.0);
        self.dt = dt;
        let mut u = self.u.clone();
        let mut out = Step::default();
        let (mut r, mut size, mut next) = self.evaluate(&u, t, true)?;
        let ratio = |r: &[f64], size: f64| dot(r, r).sqrt() / size;
        loop {
            out.residual = ratio(&r, size);
            if out.residual <= self.settings.tolerance {
                break;
            }
            if out.iterations == self.settings.max_iterations || !out.residual.is_finite() {
                return Err(Error::new(
                    codes::MARCH,
                    format!(
                        "the step did not reach balance: out-of-balance forces {:.1e} of the \
                         element forces after {} iterations; take a smaller time step",
                        out.residual, out.iterations
                    ),
                ));
            }
            let (du, linear) = self.solve(&r)?;
            out.iterations += 1;
            out.linear += linear;
            // The stresses follow from a potential (associated flow), so the
            // work of the out-of-balance forces along `du` falls steadily
            // with the length of the step: a step that goes past its zero is
            // shortened to near it. Yielding makes the forces a line with
            // kinks, on which the full steps can jump to and fro.
            let start = dot(&r, &du);
            let (mut lo, mut hi) = ((0.0, start), None);
            let mut scale = 1.0;
            for tries in 0.. {
                let mut v = u.clone();
                for (x, m) in v.iter_mut().zip(&self.map) {
                    if let Some(i) = m {
                        *x += scale * du[*i];
                    }
                }
                (r, size, next) = self.evaluate(&v, t, true)?;
                let work = dot(&r, &du);
                if work >= -0.2 * start.abs() && (hi.is_none() || work <= 0.2 * start.abs())
                    || tries == 12
                    || ratio(&r, size) <= self.settings.tolerance
                {
                    u = v;
                    break;
                }
                if work < 0.0 {
                    hi = Some((scale, work));
                } else {
                    lo = (scale, work);
                }
                if let Some(h) = hi {
                    // between the secant and the middle: it neither creeps
                    // nor leaves the interval
                    let secant = lo.0 + (h.0 - lo.0) * lo.1 / (lo.1 - h.1);
                    scale = 0.5 * (secant + 0.5 * (lo.0 + h.0));
                }
            }
        }
        self.u = u;
        self.pressure.copy_from_slice(&self.target);
        if let Some((s0, s1)) = self.set.as_mut() {
            s0.copy_from_slice(s1);
        }
        self.note_set(&next);
        for ((p, s), n) in self.points.iter_mut().zip(&mut self.strain).zip(next) {
            for ((p, s), (np, ns)) in p.iter_mut().zip(s).zip(n) {
                *p = np;
                *s = ns;
            }
        }
        Ok(out)
    }

    /// The solid share of the volume of the part.
    pub fn solid_fraction(&self) -> f64 {
        let (mut all, mut solid) = (0.0, 0.0);
        for (e, el) in self.model.solids.iter().enumerate() {
            let x = self.model.solid_coords(e);
            for (p, (pt, w)) in self.points[e].iter().zip(rule(el.kind)) {
                let v = w * solid::gradients(el.kind, &x, pt).map_or(0.0, |g| g.2);
                all += v;
                if p.solid {
                    solid += v;
                }
            }
        }
        solid / all
    }

    /// Per node the pressure at which its material set (Pa): the mean over
    /// the solid integration points next to it, 0 where none is solid.
    pub fn born_at_nodes(&self) -> Vec<f64> {
        self.solid_mean(&|p| p.born)
    }

    /// Per node the temperature at which its material set (K), in the same
    /// way.
    pub fn set_temperature_at_nodes(&self) -> Vec<f64> {
        self.solid_mean(&|p| p.start)
    }

    /// How far every node has moved since its material set (m): 0 where it
    /// is melt, and since the start where it was solid from the start.
    pub fn since_set(&self) -> Vec<[f64; 3]> {
        (self.at_set.iter().enumerate())
            .map(|(n, a)| match a {
                Some(a) => std::array::from_fn(|d| self.u[DOFS * n + d] - a[d]),
                None => [0.0; 3],
            })
            .collect()
    }

    /// Keeps the displacements of the nodes next to the points that set in
    /// the step that ends at `next`, and forgets those of the melt.
    fn note_set(&mut self, next: &[Vec<(Point, [f64; 6])>]) {
        let mut solid = vec![false; self.model.nodes.len()];
        for (el, points) in self.model.solids.iter().zip(next) {
            if points.iter().any(|p| p.0.solid) {
                for &n in el.used() {
                    solid[n] = true;
                }
            }
        }
        for (n, a) in self.at_set.iter_mut().enumerate() {
            if !solid[n] {
                *a = None;
            } else if a.is_none() {
                *a = Some(std::array::from_fn(|d| self.u[DOFS * n + d]));
            }
        }
    }

    fn solid_mean(&self, of: &dyn Fn(&Point) -> f64) -> Vec<f64> {
        let mut sum = vec![(0.0, 0.0); self.model.nodes.len()];
        for (e, el) in self.model.solids.iter().enumerate() {
            let x = el.kind.natural_nodes();
            let points = rule(el.kind);
            for (&n, x) in el.used().iter().zip(&x) {
                let far =
                    |a: &[f64; 3]| -> f64 { a.iter().zip(x).map(|(a, b)| (a - b) * (a - b)).sum() };
                let i = (0..points.len())
                    .min_by(|&i, &j| far(&points[i].0).total_cmp(&far(&points[j].0)))
                    .unwrap_or(0);
                let p = &self.points[e][i];
                if p.solid {
                    sum[n].0 += of(p);
                    sum[n].1 += 1.0;
                }
            }
        }
        sum.iter()
            .map(|&(s, c)| if c > 0.0 { s / c } else { 0.0 })
            .collect()
    }

    /// Per node the mean over its elements of the state of the integration
    /// point next to it: the stress, the equivalent plastic strain and the
    /// solid share.
    pub fn at_nodes(&self) -> Vec<NodeState> {
        let mut out = vec![([0.0; 6], 0.0, 0.0); self.model.nodes.len()];
        let mut count = vec![0.0; out.len()];
        let near = |kind: Kind| -> Vec<usize> {
            let points = rule(kind);
            let far = |a: &[f64; 3], b: &[f64; 3]| -> f64 {
                a.iter().zip(b).map(|(a, b)| (a - b) * (a - b)).sum()
            };
            kind.natural_nodes()
                .iter()
                .map(|x| {
                    (0..points.len())
                        .min_by(|&i, &j| far(&points[i].0, x).total_cmp(&far(&points[j].0, x)))
                        .unwrap_or(0)
                })
                .collect()
        };
        let (hex, tet) = (near(Kind::Hex20), near(Kind::Tet10));
        for (e, el) in self.model.solids.iter().enumerate() {
            let near = if el.kind == Kind::Hex20 { &hex } else { &tet };
            for (&n, &i) in el.used().iter().zip(near) {
                let p = &self.points[e][i];
                for (a, b) in out[n].0.iter_mut().zip(&p.stress) {
                    *a += b;
                }
                out[n].1 += p.equivalent;
                out[n].2 += f64::from(u8::from(p.solid));
                count[n] += 1.0;
            }
        }
        for (o, &c) in out.iter_mut().zip(&count) {
            if c > 0.0 {
                o.0 = o.0.map(|x| x / c);
                o.1 /= c;
                o.2 /= c;
            }
        }
        out
    }
}
