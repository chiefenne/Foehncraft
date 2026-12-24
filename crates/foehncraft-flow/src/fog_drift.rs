//! Fog droplets that merge, settle and deposit on walls (fog track C8,
//! D513): `[fog.coagulation]` and `[fog.drift]`. The formulas are those of
//! [`foehncraft_kernels::coagulation`]; this module takes them to the cells
//! and faces of the mesh.
//!
//! The fog step of a time step ([`crate::fog::Fog::react`]) is split: first
//! the **drift** of the droplets relative to the gas over the faces, then
//! their **merging** in each cell, then nucleation and growth.
//!
//! **Drift.** Every quadrature node falls at its own terminal velocity V_i
//! along the gravity. The flux of a face is that of the cell the node comes
//! from (first-order upwind, node by node, so that the moments of a cell
//! stay a realisable set): V_i·S times the node's number, moments, liquid
//! and nuclei. In the frame of the mixture's mass velocity the liquid flux
//! is (1 − Y_l) ρ Y_l V_i, and the gas flows back with the same mass at the
//! composition of the cell the droplets reach, so the mass of a cell is not
//! changed (Σ J_i = 0) and the continuity stays as it is. The energy
//! equation takes the enthalpy the two flows carry. The fluxes are explicit
//! from the state at the start of the step; a node leaves a cell with at
//! most nine tenths of its content per step (a quarter with BDF2).
//!
//! **Deposition.** On a wall the node goes at the velocity of
//! [`cg::wall_velocity`]: the turbulent transport through the wall layer
//! after Wood (1981) with the friction velocity of the RANS model, taken
//! from the mean concentration of his pipe to that of the wall cell
//! ([`cg::at_wall_distance`]), and the fall towards the wall. What arrives stays there: its liquid is a sink of
//! the gas (species, continuity, and its enthalpy at the temperature of the
//! cell), its number leaves the moments. Every other boundary lets no
//! droplet drift through.

// `!(x > 0.0)` is deliberate (a NaN is refused).
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use foehncraft_kernels::coagulation as cg;
use foehncraft_kernels::nucleation as nk;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use anyhow::Result;

use crate::fog::{Nuclei, bad, cbrt, realisable};

/// Moments of a cell.
const NM: usize = 2 * nk::MAX_NODES;
/// Nodes of a cell.
const NN: usize = nk::MAX_NODES;
/// The part of a node's content that may leave a cell in one step, with
/// BDF1 and with BDF2 for the liquid (above 2 − √3 = 0.27 its explicit
/// upwind step rings below zero).
const MOST: [f64; 2] = [0.9, 0.25];

fn yes() -> bool {
    true
}

fn one() -> f64 {
    1.0
}

/// `[fog.coagulation]`: droplets that meet merge (C8, D513). The table
/// alone switches it on.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FogCoagulation {
    /// Brownian motion, Fuchs (1964) over all Knudsen numbers (default
    /// true): decides below about 1 µm.
    #[serde(default = "yes")]
    pub brownian: bool,
    /// Turbulence below the Kolmogorov length: the shear and the different
    /// inertia of unequal droplets, Saffman and Turner (1956) with ε of the
    /// RANS model (default true; nothing without one).
    #[serde(default = "yes")]
    pub turbulent: bool,
    /// Large droplets that fall onto small ones, with the collision
    /// efficiency of Long (1974) (default true; needs `[gravity]`).
    #[serde(default = "yes")]
    pub gravitational: bool,
    /// Factor on the rate (default 1; the knob of a calibration).
    #[serde(default = "one")]
    pub factor: f64,
}

impl Default for FogCoagulation {
    fn default() -> Self {
        Self {
            brownian: true,
            turbulent: true,
            gravitational: true,
            factor: 1.0,
        }
    }
}

/// `[fog.drift] deposition`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "kebab-case")]
pub enum Deposition {
    /// Turbulent deposition on smooth walls after Wood (1981), together
    /// with the fall onto the wall (the default).
    #[default]
    Wood,
    /// Only the fall onto the walls below.
    Settling,
    /// No droplet stays on a wall.
    None,
}

/// `[fog.drift]`: the droplets move relative to the gas (C8, D513). The
/// table alone switches it on.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FogDrift {
    /// The droplets fall through the gas at their terminal velocity
    /// (default true; needs `[gravity]`).
    #[serde(default = "yes")]
    pub settling: bool,
    /// What the walls take: `wood` (the default), `settling` or `none`.
    #[serde(default)]
    pub deposition: Deposition,
}

impl Default for FogDrift {
    fn default() -> Self {
        Self {
            settling: true,
            deposition: Deposition::Wood,
        }
    }
}

/// The gravity of `case` and its magnitude (0 without `[gravity]`).
fn gravity(case: &crate::case::FlowCase) -> ([f64; 3], f64) {
    let g = case.gravity.as_ref().map_or([0.0; 3], |g| g.vector);
    (g, (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt())
}

/// True with a RANS model, whose ε and friction velocity the fog takes.
fn rans(case: &crate::case::FlowCase) -> bool {
    !case.turbulence.is_laminar() && case.les.is_none()
}

/// The checks of `[fog.coagulation]` and `[fog.drift]` (FOG001).
pub(crate) fn validate(case: &crate::case::FlowCase) -> Result<()> {
    let Some(f) = &case.fog else {
        return Ok(());
    };
    let (_, g) = gravity(case);
    if let Some(c) = &f.coagulation {
        if !(c.factor > 0.0 && c.factor.is_finite()) {
            return Err(bad(
                "fog.coagulation.factor",
                "[fog.coagulation] factor must be > 0",
            ));
        }
        if !(c.brownian || c.turbulent && rans(case) || c.gravitational && g > 0.0) {
            return Err(bad(
                "fog.coagulation",
                "[fog.coagulation] nothing makes the droplets meet: `brownian` is off, \
                 `turbulent` needs a RANS turbulence model and `gravitational` needs [gravity]",
            ));
        }
    }
    let Some(d) = &f.drift else {
        return Ok(());
    };
    let falls = d.settling && g > 0.0;
    if !falls && !(d.deposition == Deposition::Wood && rans(case)) {
        return Err(bad(
            "fog.drift",
            "[fog.drift] nothing moves the droplets: `settling` needs [gravity], and \
             deposition = \"wood\" without gravity needs a RANS turbulence model",
        ));
    }
    if case.energy.as_ref().is_some_and(|e| !e.mixture_enthalpy) {
        return Err(bad(
            "energy.mixture_enthalpy",
            "[fog.drift] needs [energy] mixture_enthalpy on: the droplets carry their own \
             enthalpy h_s,l from cell to cell",
        ));
    }
    if crate::compressible::wanted(case) {
        return Err(bad(
            "fog.drift",
            "[fog.drift] does not yet work in the all-speed form ([energy] density = \
             \"compressible\")",
        ));
    }
    if case.mesh_motion.is_some() {
        return Err(bad(
            "fog.drift",
            "[fog.drift] does not yet work on a deforming mesh ([mesh_motion])",
        ));
    }
    if case.run.ranks.iter().any(|&r| r > 1) {
        return Err(bad(
            "fog.drift",
            "[fog.drift] does not yet run on several ranks ([run] ranks); [fog.coagulation] does",
        ));
    }
    let closed = !case.boundary.values().any(|b| b.is_open());
    if closed && d.deposition != Deposition::None && !crate::density::wanted(case) {
        return Err(bad(
            "fog.drift.deposition",
            "[fog.drift] the droplets that deposit take their mass out of the gas, and a closed \
             domain (no inlet, no outlet) of constant density has no room for that: set [energy] \
             density = \"variable\" with thermodynamic_pressure = \"closed-volume\" and an \
             ideal-gas fluid density, or deposition = \"none\"",
        ));
    }
    Ok(())
}

/// The droplets of one cell at the start of its fog step.
#[derive(Clone, Copy)]
pub(crate) struct Droplets {
    /// Their moments per m³ (radii in m), tied to the liquid.
    pub mu: [f64; NM],
    /// The nuclei per m³.
    pub nu: Nuclei,
    /// The fog liquid (kg/m³).
    pub liquid: f64,
    /// Temperature (K).
    pub t: f64,
    /// The gas around them.
    pub gas: cg::CoagInput,
}

/// Merges the droplets of a cell over `dt` (C8): the moments `mu` per m³
/// with `nodes` nodes and `nm` transported moments, and the nuclei in them.
/// A merged droplet leaves one particle when it evaporates, so of two
/// droplets on nuclei one nucleus is lost; the core and the solute of both
/// are kept. Explicit sub-steps of second order (Heun) in which at most a
/// tenth of the droplets merge. Returns (droplets lost per m³, sub-steps,
/// ran out of `most` sub-steps).
#[allow(clippy::too_many_arguments)]
pub(crate) fn coagulate(
    gas: &cg::CoagInput,
    mu: &mut [f64; NM],
    nm: usize,
    nodes: usize,
    nu: &mut Nuclei,
    np: usize,
    dt: f64,
    most: usize,
) -> (f64, u32, bool) {
    if !(mu[0] > 0.0) {
        return (0.0, 0, false);
    }
    let n0 = mu[0];
    // Σ w r³ of one node, whose second moment follows from it
    let v = mu[1] * (mu[1] / mu[0]) * (mu[1] / mu[0]);
    let rates = |m: &[f64; NM]| -> ([f64; NM], f64) {
        let q = nk::quadrature(&m[..nm], nodes);
        let b = cg::node_kernels(gas, &q);
        let mut s = [0.0; NM];
        let e = cg::sources(&q, &b, &mut s[..nm]);
        (s, e)
    };
    let add = |m: &[f64; NM], s: &[f64; NM], h: f64| -> [f64; NM] {
        let mut o = *m;
        for k in 0..nm {
            o[k] = (m[k] + h * s[k]).max(0.0);
        }
        if nm == 2 {
            o[1] = cbrt(o[0] * o[0] * v);
        }
        realisable(o, nm, nodes)
    };
    let (mut left, mut steps, mut capped) = (dt, 0u32, false);
    while left > 1e-14 * dt {
        let (s, e) = rates(mu);
        if !(e > 0.0) {
            break;
        }
        if steps as usize >= most {
            capped = true;
            break;
        }
        steps += 1;
        let h = left.min(0.1 * mu[0] / e);
        let (s2, _) = rates(&add(mu, &s, h));
        let mut mean = s;
        for k in 0..nm {
            mean[k] = 0.5 * (s[k] + s2[k]);
        }
        let new = add(mu, &mean, h);
        // two droplets on nuclei make one
        let act: f64 = (0..np).map(|p| nu.active(p)).sum();
        if act > 0.0 {
            let x = (act / mu[0]).min(1.0);
            let f = (1.0 - x * (mu[0] - new[0]).max(0.0) / mu[0]).max(0.0);
            for p in 0..np {
                nu.total[p] = nu.free[p] + f * nu.active(p);
            }
        }
        *mu = new;
        left -= h;
    }
    (n0 - mu[0], steps, capped)
}

/// A wall face that takes droplets.
#[derive(Clone, Copy)]
struct WallFace {
    /// Its face index.
    face: u32,
    /// Its boundary (an index of [`Drift::walls`]).
    wall: u16,
}

/// What one boundary has taken (`fog_deposition.csv`).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct Deposit {
    /// The boundary.
    pub boundary: String,
    /// Its area (m²).
    pub area: f64,
    /// Liquid deposited since the start of the run (kg).
    pub liquid_kg: f64,
    /// Droplets deposited since the start of the run.
    pub droplets: f64,
    /// Liquid deposited per second in the last step (kg/s).
    pub rate_kg_s: f64,
}

/// The drift of the fog of a case: what does not change over the run, and
/// what the walls have taken.
pub(crate) struct Drift {
    cfg: FogDrift,
    /// Direction and magnitude of the gravity (0: no settling).
    dir: [f64; 3],
    g: f64,
    /// Wood's turbulent deposition (a RANS model is there).
    turbulent: bool,
    /// The species take BDF2.
    second: bool,
    /// The turbulent Schmidt number of the species.
    sc_t: f64,
    faces: Vec<WallFace>,
    walls: Vec<(String, f64)>,
    /// Per wall face, liquid (kg) and droplets of the steps before the last.
    taken: Vec<[f64; 2]>,
    /// The last step: its end time and size, and per wall face the liquid
    /// (kg/s) and the droplets (1/s). A repeated step replaces it.
    last: Option<(f64, f64, Vec<[f64; 2]>)>,
}

/// The fluxes of one drift step into the cells.
#[derive(Default)]
pub(crate) struct Fluxes {
    /// Transported species (kg/s), the deposited liquid not taken off.
    pub species: Vec<Vec<f64>>,
    /// Moments (m^k/s).
    pub moments: Vec<Vec<f64>>,
    /// Nuclei on droplets per population (1/s), core and solute (m³/s).
    pub active: Vec<Vec<f64>>,
    pub core: Vec<f64>,
    pub solute: Vec<f64>,
    /// Sensible enthalpy (W), interior faces only.
    pub heat: Vec<f64>,
    /// Liquid that leaves for the walls (kg/s, ≥ 0).
    pub deposit: Vec<f64>,
    /// Deposited liquid (kg/s) and droplets (1/s) of all walls.
    pub total: [f64; 2],
    /// Cells whose outflow was cut to [`MOST`] of their content.
    pub limited: usize,
    /// Mean fall speed of the liquid per cell (m/s).
    pub fall: Vec<f64>,
}

/// One node of a cell as the faces see it: what a volume of it holds.
#[derive(Clone, Copy, Default)]
struct Node {
    r: f64,
    /// Number, and its part of the cell's droplets.
    share: f64,
    m: [f64; NM],
    liquid: f64,
    /// Fall speed (m/s), and the cut of its fluxes.
    v: f64,
    cut: f64,
}

impl Drift {
    /// The drift of `case` on the boundaries of `mesh`.
    pub(crate) fn of(
        case: &crate::case::FlowCase,
        cfg: &FogDrift,
        mesh: &foehncraft_mesh::Mesh,
        geo: &foehncraft_mesh::Geometry,
    ) -> Self {
        let (v, g) = gravity(case);
        let g = if cfg.settling { g } else { 0.0 };
        let dir = if g > 0.0 {
            [v[0] / g, v[1] / g, v[2] / g]
        } else {
            [0.0; 3]
        };
        let (mut faces, mut walls) = (Vec::new(), Vec::new());
        if cfg.deposition != Deposition::None {
            for b in &mesh.boundaries {
                if matches!(
                    case.boundary.get(&b.name),
                    Some(crate::bc::BoundaryCondition::Wall { .. })
                ) {
                    let w = walls.len() as u16;
                    let mut area = 0.0;
                    for f in b.range() {
                        faces.push(WallFace {
                            face: f as u32,
                            wall: w,
                        });
                        let a = geo.face_area[f];
                        area += (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                    }
                    walls.push((b.name.clone(), area));
                }
            }
        }
        Self {
            cfg: cfg.clone(),
            dir,
            g,
            turbulent: cfg.deposition == Deposition::Wood && rans(case),
            sc_t: case.species.as_ref().map_or(0.7, |s| s.turbulent_schmidt),
            second: case
                .time
                .as_ref()
                .is_some_and(|t| t.scheme != crate::transient::TimeScheme::Bdf1),
            taken: vec![[0.0; 2]; faces.len()],
            faces,
            walls,
            last: None,
        }
    }

    /// True when the walls take the friction velocity of the RANS model.
    pub(crate) fn turbulent(&self) -> bool {
        self.turbulent
    }

    /// True when droplets can leave the gas.
    pub(crate) fn deposits(&self) -> bool {
        !self.faces.is_empty()
    }

    /// The drift over the step of size `dt` that ends at `time`: the fluxes
    /// from the droplets `cells`, the mass fractions `y` of the transported
    /// species (the liquid is number `il`) and the friction velocity and
    /// y⁺ `layer` per boundary face. `sens(i, T)` is the sensible enthalpy of
    /// species `i` (the closure last).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn step(
        &mut self,
        d: &foehncraft_fv::disc::Discretisation,
        cells: &[Droplets],
        y: &[Vec<f64>],
        il: usize,
        nm: usize,
        nodes: usize,
        np: usize,
        layer: Option<&[[f64; 2]]>,
        dt: f64,
        time: f64,
        sens: &(dyn Fn(usize, f64) -> f64 + Sync),
    ) -> Fluxes {
        use rayon::prelude::*;
        let nc = cells.len();
        let ns = y.len();
        let ni = d.n_interior;
        let mut out = Fluxes {
            species: vec![vec![0.0; nc]; ns],
            moments: vec![vec![0.0; nc]; nm],
            active: vec![vec![0.0; nc]; np],
            core: vec![0.0; if np > 0 { nc } else { 0 }],
            solute: vec![0.0; if np > 0 { nc } else { 0 }],
            heat: vec![0.0; nc],
            deposit: vec![0.0; nc],
            fall: vec![0.0; nc],
            ..Default::default()
        };
        // the nodes of every cell
        let mut nds: Vec<[Node; NN]> = cells
            .par_iter()
            .map(|c| {
                let mut o = [Node::default(); NN];
                if !(c.mu[0] > 0.0) || !(c.liquid > 0.0) {
                    return o;
                }
                let q = nk::quadrature(&c.mu[..nm], nodes);
                let (mut w, mut v3) = (0.0, 0.0);
                for i in 0..q.n {
                    w += q.w[i];
                    v3 += q.w[i] * q.r[i] * q.r[i] * q.r[i];
                }
                if !(w > 0.0) || !(v3 > 0.0) {
                    return o;
                }
                let gas = cg::CoagInput { g: self.g, ..c.gas };
                for i in 0..q.n {
                    let (r, n) = (q.r[i], q.w[i]);
                    let mut p = n;
                    for k in 0..nm {
                        o[i].m[k] = p;
                        p *= r;
                    }
                    o[i].r = r;
                    o[i].share = n / w;
                    o[i].liquid = c.liquid * n * r * r * r / v3;
                    o[i].v = cg::fall_speed(&gas, r);
                    o[i].cut = 1.0;
                }
                o
            })
            .collect();
        // the area of a cell the droplets fall out of, projected on the
        // gravity (interior faces), and the velocities onto the walls
        let s = |f: usize| {
            let a = d.face_area.get(f);
            a[0] * self.dir[0] + a[1] * self.dir[1] + a[2] * self.dir[2]
        };
        let mut open = vec![0.0; nc];
        if self.g > 0.0 {
            for f in 0..ni {
                let sf = s(f);
                if sf > 0.0 {
                    open[d.owner[f] as usize] += sf;
                } else if f < d.periodic {
                    open[d.neighbour[f] as usize] -= sf;
                }
            }
        }
        let onto: Vec<[f64; NN]> = self
            .faces
            .iter()
            .map(|w| {
                let f = w.face as usize;
                let c = d.owner[f] as usize;
                let a = d.face_area.get(f);
                let area = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                let g = &cells[c].gas;
                let nu = g.mu / g.rho_g;
                let [ut, yp] = layer.map_or([0.0; 2], |u| u[f - ni]);
                let mut o = [0.0; NN];
                for (o, n) in o.iter_mut().zip(&nds[c]) {
                    if !(n.r > 0.0) {
                        continue;
                    }
                    let vt = if ut > 0.0 {
                        let tau = cg::relaxation_time(g, n.r) * ut * ut / nu;
                        let v = cg::wood(tau, nu / cg::brownian_diffusivity(g, n.r));
                        ut * cg::at_wall_distance(v, yp, self.sc_t)
                    } else {
                        0.0
                    };
                    *o = area * cg::wall_velocity(vt, n.v * s(f) / area);
                }
                o
            })
            .collect();
        // a node leaves with at most `MOST` of its content per step
        let mut flow: Vec<[f64; NN]> = nds
            .iter()
            .zip(&open)
            .map(|(n, a)| std::array::from_fn(|i| n[i].v * a))
            .collect();
        for (w, o) in self.faces.iter().zip(&onto) {
            let c = d.owner[w.face as usize] as usize;
            for i in 0..NN {
                flow[c][i] += o[i];
            }
        }
        // (the cells a fog has all but left, and the second node of droplets of
        // one size, hold traces without a true size: cut, but not counted)
        let traces = 1e-4 * cells.iter().map(|c| c.liquid).fold(0.0, f64::max);
        for c in 0..nc {
            let lim = MOST[usize::from(self.second)] * d.cell_volume[c] / dt;
            let mut cut = false;
            let (mut m, mut l) = (0.0, 0.0);
            for i in 0..NN {
                m += nds[c][i].liquid * nds[c][i].v;
                l += nds[c][i].liquid;
                if flow[c][i] > lim {
                    nds[c][i].cut = lim / flow[c][i];
                    cut |= nds[c][i].liquid > traces;
                }
            }
            out.limited += usize::from(cut);
            if l > 0.0 {
                out.fall[c] = m / l;
            }
        }
        // the enthalpies of the two flows: the liquid, and the gas of a cell
        let gas_of = |c: usize| -> ([f64; foehncraft_kernels::species::MAX_SPECIES], f64) {
            let mut g = [0.0; foehncraft_kernels::species::MAX_SPECIES];
            let mut rest = 1.0;
            let mut sum = 0.0;
            for i in 0..ns {
                if i != il {
                    g[i] = y[i][c].max(0.0);
                    sum += g[i];
                }
                rest -= y[i][c].max(0.0);
            }
            g[ns] = rest.max(0.0);
            sum += g[ns];
            let mut h = 0.0;
            for i in 0..=ns {
                g[i] /= sum.max(1e-30);
                if g[i] > 0.0 {
                    h += g[i] * sens(i, cells[c].t);
                }
            }
            (g, h)
        };
        // the interior faces
        if self.g > 0.0 {
            for f in 0..ni {
                let sf = s(f);
                if sf == 0.0 {
                    continue;
                }
                let (o, n) = (d.owner[f] as usize, d.neighbour[f] as usize);
                let (from, to) = if sf > 0.0 { (o, n) } else { (n, o) };
                if !(nds[from][0].r > 0.0) {
                    continue;
                }
                // (a periodic face stands once on each side: the owner's)
                let both = f < d.periodic;
                let (lose, gain) = (both || from == o, both || to == o);
                let yl = (cells[from].liquid / cells[from].gas.rho_g).clamp(0.0, 1.0);
                let mut j = 0.0;
                let mut num = 0.0;
                for q in &nds[from] {
                    let a = q.v * q.cut * sf.abs() * (1.0 - yl);
                    if !(a > 0.0) {
                        continue;
                    }
                    j += a * q.liquid;
                    num += a * q.share;
                    for k in 0..nm {
                        if lose {
                            out.moments[k][from] -= a * q.m[k];
                        }
                        if gain {
                            out.moments[k][to] += a * q.m[k];
                        }
                    }
                }
                let mut nuclei = |c: usize, x: f64| {
                    let e = &cells[from].nu;
                    for p in 0..np {
                        out.active[p][c] += x * e.active(p);
                    }
                    if np > 0 {
                        out.core[c] += x * e.core;
                        out.solute[c] += x * e.solute;
                    }
                };
                if lose {
                    nuclei(from, -num);
                }
                if gain {
                    nuclei(to, num);
                }
                let (g, hg) = gas_of(to);
                let q = j * (sens(il, cells[from].t) - hg);
                for i in 0..ns {
                    let ji = if i == il { j } else { -j * g[i] };
                    if lose {
                        out.species[i][from] -= ji;
                    }
                    if gain {
                        out.species[i][to] += ji;
                    }
                }
                if lose {
                    out.heat[from] -= q;
                }
                if gain {
                    out.heat[to] += q;
                }
            }
        }
        // the walls
        let mut now = vec![[0.0; 2]; self.faces.len()];
        for ((w, a), now) in self.faces.iter().zip(&onto).zip(&mut now) {
            let c = d.owner[w.face as usize] as usize;
            let mut num = 0.0;
            for (q, a) in nds[c].iter().zip(a) {
                let a = a * q.cut;
                if !(a > 0.0) {
                    continue;
                }
                now[0] += a * q.liquid;
                now[1] += a * q.m[0];
                num += a * q.share;
                for k in 0..nm {
                    out.moments[k][c] -= a * q.m[k];
                }
            }
            let e = &cells[c].nu;
            for p in 0..np {
                out.active[p][c] -= num * e.active(p);
            }
            if np > 0 {
                out.core[c] -= num * e.core;
                out.solute[c] -= num * e.solute;
            }
            out.deposit[c] += now[0];
        }
        use foehncraft_core::exact::ExactSumIter as _;
        out.total = [
            now.iter().map(|x| x[0]).exact_sum(),
            now.iter().map(|x| x[1]).exact_sum(),
        ];
        // a step taken back and repeated replaces what it had deposited
        if let Some((t1, h1, r)) = self.last.take()
            && t1 <= time - 1e-9 * dt
        {
            for (a, b) in self.taken.iter_mut().zip(&r) {
                a[0] += h1 * b[0];
                a[1] += h1 * b[1];
            }
        }
        self.last = Some((time, dt, now));
        out
    }

    /// Per cell the deposition rate (kg/(m² s)) and the liquid deposited
    /// since the start of the run (kg/m²) on its walls that take droplets.
    pub(crate) fn wall_fields(&self, d: &foehncraft_fv::disc::Discretisation) -> [Vec<f64>; 2] {
        let nc = d.n_cells;
        let (mut area, mut rate, mut sum) = (vec![0.0; nc], vec![0.0; nc], vec![0.0; nc]);
        for (i, w) in self.faces.iter().enumerate() {
            let f = w.face as usize;
            let c = d.owner[f] as usize;
            let a = d.face_area.get(f);
            area[c] += (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            sum[c] += self.taken[i][0];
            if let Some((_, h, r)) = &self.last {
                rate[c] += r[i][0];
                sum[c] += h * r[i][0];
            }
        }
        for c in 0..nc {
            if area[c] > 0.0 {
                rate[c] /= area[c];
                sum[c] /= area[c];
            }
        }
        [rate, sum]
    }

    /// What each wall has taken since the start of the run.
    pub(crate) fn deposits_per_wall(&self) -> Vec<Deposit> {
        let mut v: Vec<Deposit> = self
            .walls
            .iter()
            .map(|(b, a)| Deposit {
                boundary: b.clone(),
                area: *a,
                ..Default::default()
            })
            .collect();
        for (i, w) in self.faces.iter().enumerate() {
            let o = &mut v[w.wall as usize];
            o.liquid_kg += self.taken[i][0];
            o.droplets += self.taken[i][1];
            if let Some((_, h, r)) = &self.last {
                o.liquid_kg += h * r[i][0];
                o.droplets += h * r[i][1];
                o.rate_kg_s += r[i][0];
            }
        }
        v
    }

    /// The settings.
    pub(crate) fn config(&self) -> &FogDrift {
        &self.cfg
    }
}
