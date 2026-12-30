//! Conduction across region interfaces and in orthotropic solids (stage 7,
//! PR 7d2; D157 §9.1, §9.2, D116, L48).
//!
//! **Interface faces.** Between two regions (fluid–solid, solid–solid) the
//! temperature gradient jumps, and a contact resistance R″_c (m²K/W) or a
//! thin wall t/k may sit in the face. With the normal distances δ_P, δ_N
//! of the two centroids to the face and the face-normal temperatures
//!
//!   T̃_P = T_P + ∇T_P·(r_P − δ_P n̂),   r_P = x_f − x_P   (likewise T̃_N),
//!
//! the heat flux from P to N is the series
//!
//!   q = (T̃_P − T̃_N + c_P R_P + c_N R_N) / (R_P + R″_c + R_N),
//!   R_P = δ_P / k_n,P (or 1/h_w of a turbulent fluid side, §9.4),
//!
//! with k_n = n̂·K·n̂ and c = −(K n̂ − k_n n̂)·∇T the part of the flux of an
//! orthotropic side that its tangential gradient drives (zero for an
//! isotropic material). The face temperatures of the two sides are
//! T_f,a = T̃_P − R_P (q − c_P) and T_f,b = T̃_N + R_N (q − c_N); they
//! differ by q R″_c.
//!
//! **One-sided gradients (§9.2).** The least-squares gradient of a cell
//! next to an interface takes the face temperature of its own side at x_f
//! in place of the cell across, so that every region's gradient sees only
//! its own material. With piecewise-linear T the gradients, the face
//! temperatures and the fluxes are then exact on any mesh and at any
//! conductivity ratio. The face temperature depends on the gradient of the
//! own cell and on that of the cell across: the first part goes into the
//! least squares ([`Conduction::own_side`]), the gradient across comes from
//! the last pass, a few passes per sweep (deferred), and converges with the
//! outer iterations.
//!
//! **Orthotropic conductivity.** The face conductivity of the matrix is
//! k_n of the face normal; the rest of the flux, −(K S − k_n S)·∇T_f
//! (tangential to the face), is a deferred correction with the
//! interpolated gradient, on interior faces of a region and on its
//! boundary faces with a fixed temperature (a convection boundary with the
//! weight (1 − a) of its face value; a flux boundary carries its given
//! flux).
//!
//! All this is a correction of the face constants b_f of the device's face
//! assembly (one number per face: added to P, subtracted from N, so heat
//! flux continuity holds to round-off at every iteration, D117 (1)), and of
//! the gradient of the interface cells, both on the host; the device
//! kernels stay those of every scalar (CPU and GPU alike).

use crate::device::{Buf, Buf3, FlowDevice};
use crate::hostloop;
use anyhow::Result;
use foehncraft_mesh::{Geometry, Mesh};
use serde::{Deserialize, Serialize};

/// `[interfaces.<name>]`: a contact resistance or a thin wall between two
/// regions (stage 7d2, D157 §9.1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterfaceSection {
    /// The two regions: solid regions of `[regions]`, a fluid region, or
    /// `fluid` (all fluid cells).
    pub regions: [String; 2],
    /// The thermal contact resistance R″_c (m² K/W, ≥ 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact_resistance: Option<f64>,
    /// A thin wall in the face, as the resistance t/k (no heat capacity;
    /// the full thin wall with layers is D189).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thin_wall: Option<ThinWallSection>,
    /// The gap that opens between a casting and its mould (stage M1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub casting_gap: Option<CastingGapSection>,
    /// A phase-change interface between a liquid region (first) and a
    /// vapour region (second): the surface of the wick of a heat pipe
    /// ([`crate::phase`], D401).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<crate::phase::PhaseChangeSection>,
}

/// `thin_wall = { thickness, conductivity | material }`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ThinWallSection {
    /// t (m, > 0).
    pub thickness: f64,
    /// k (W/(m K), > 0).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    /// A material with one conductivity (k at the face temperature).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
}

/// `casting_gap`: the heat transfer between a metal and its mould. Melt
/// wets the mould with a high coefficient; the casting that has set shrinks
/// away from it, and an air gap opens.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct CastingGapSection {
    /// The heat transfer coefficient (W/(m² K)) while the metal at the
    /// interface is liquid.
    pub liquid: f64,
    /// The coefficient once it is solid; between them it follows the liquid
    /// fraction of the metal cell at the interface. Default: `liquid`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub solid: Option<f64>,
    /// The length (m) over which the solid casting shrinks away from this
    /// face, for example half its width: a gap β L (T_s − T) opens below the
    /// solidus T_s. Needs `expansion` and `gas_conductivity`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shrinkage_length: Option<f64>,
    /// The linear expansion coefficient β (1/K) of the solid metal.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expansion: Option<f64>,
    /// The conductivity (W/(m K)) of the gas in the gap.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gas_conductivity: Option<f64>,
}

impl CastingGapSection {
    /// What does not fit, in words.
    pub(crate) fn mistake(&self) -> Option<String> {
        let ok = |v: f64| v > 0.0 && v.is_finite();
        if !ok(self.liquid) || !self.solid.is_none_or(ok) {
            return Some("needs `liquid` > 0 and `solid` > 0 (W/(m² K))".to_string());
        }
        let parts = [self.shrinkage_length, self.expansion, self.gas_conductivity];
        let given = parts.iter().flatten().count();
        if given != 0 && given != 3 || !parts.iter().flatten().all(|v| ok(*v)) {
            return Some(
                "shrinkage_length, expansion and gas_conductivity go together, each > 0".into(),
            );
        }
        None
    }

    /// R″ (m² K/W) beside metal with the liquid fraction `f` at the
    /// temperature `t`, with the solidus `ts`.
    pub(crate) fn resistance(&self, f: f64, t: f64, ts: f64) -> f64 {
        let hs = self.solid.unwrap_or(self.liquid);
        let r = 1.0 / (hs + f.clamp(0.0, 1.0) * (self.liquid - hs));
        match (self.shrinkage_length, self.expansion, self.gas_conductivity) {
            (Some(l), Some(b), Some(k)) => r + b * l * (ts - t).max(0.0) / k,
            _ => r,
        }
    }
}

/// The resistance of an `[interfaces]` entry.
#[derive(Debug, Clone)]
pub(crate) enum Resistance {
    /// The gap between a casting and its mould.
    Gap(CastingGapSection),
    /// R″_c (m² K/W).
    Fixed(f64),
    /// t and k(T) of a thin wall.
    Wall(f64, crate::materials::Curve),
}

impl Resistance {
    /// R″ at the face temperature `t`; `metal` is the liquid fraction, the
    /// temperature and the solidus of the side that melts.
    pub fn at(&self, t: f64, metal: Option<[f64; 3]>) -> f64 {
        match self {
            Resistance::Gap(g) => {
                let [f, t, ts] = metal.unwrap_or([1.0, t, 0.0]);
                g.resistance(f, t, ts)
            }
            Resistance::Fixed(r) => *r,
            Resistance::Wall(th, k) => th / k.at(t),
        }
    }
}

/// A pair of regions with interface faces, for the report.
#[derive(Debug, Clone)]
pub(crate) struct Pair {
    /// The name in the report: `interface-<solid>` between the fluid and a
    /// solid, `interface-<a>-<b>` between two solids.
    pub name: String,
    /// The regions on its two sides: the report's heat flows go into
    /// `into` (the region of the lower index, the fluid between a fluid and
    /// a solid) and come from `from`.
    pub into: String,
    pub from: String,
}

/// One interface face.
#[derive(Debug, Clone)]
pub(crate) struct IFace {
    /// The face, its owner and neighbour.
    pub f: u32,
    pub o: u32,
    pub n: u32,
    /// |S| and the unit normal.
    pub area: f64,
    pub normal: [f64; 3],
    /// r_P − δ_P n̂ and r_N + δ_N n̂ (the tangential offsets).
    pub tp: [f64; 3],
    pub tn: [f64; 3],
    /// δ_P and δ_N, the distances from the face that the resistances below
    /// are those of ([`Self::stand_off`]).
    pub dp: f64,
    pub dn: f64,
    /// The non-orthogonal vector of the face assembly, k = S − d |S|²/(d·S).
    pub kvec: [f64; 3],
    /// |S|²/(d·S) and the owner weight of the gradient interpolation.
    pub dgeo: f64,
    pub w: f64,
    /// The `[interfaces]` entry (index), if any.
    pub spec: Option<usize>,
    /// The report pair and whether the owner is on the side the heat flow
    /// is counted into (the fluid; of two solids the first in the regions'
    /// order).
    pub pair: usize,
    pub owner_into: bool,
    /// Refreshed per outer iteration: R_P, R″_c, R_N (m² K/W) and the
    /// cross vectors K n̂ − k_n n̂ of the two sides.
    pub r_p: f64,
    pub r_c: f64,
    pub r_n: f64,
    pub a_p: [f64; 3],
    pub a_n: [f64; 3],
}

impl IFace {
    /// Puts the two points between which the heat passes the face at the
    /// distances `dp` and `dn` straight before and behind its centroid. They
    /// are those of the matrix and of the wall function: for the pieces of a
    /// bent wall between two cells the distance of the cells along the mean
    /// normal, which is not that along the normal of one piece (one of its
    /// two can be negative).
    pub fn stand_off(&mut self, dp: f64, dn: f64) {
        self.tp = axpy(self.dp - dp, self.normal, self.tp);
        self.tn = axpy(dn - self.dn, self.normal, self.tn);
        (self.dp, self.dn) = (dp, dn);
    }
}

/// A point of the one-sided least-squares stencil of a cell.
#[derive(Debug, Clone, Copy)]
enum Point {
    /// A cell of the same region.
    Cell(u32),
    /// A boundary face (a φ_P + b).
    Boundary(u32),
}

/// A cell with a one-sided gradient: the points of its least squares that
/// do not change, with w_j d_j, their matrix Σ w d dᵀ, and its interface
/// faces (slot, whether the cell is the owner).
#[derive(Debug, Clone)]
struct OneCell {
    c: u32,
    pts: Vec<(Point, [f64; 3])>,
    fixed: [[f64; 3]; 3],
    faces: Vec<(u32, bool)>,
}

/// The interface and orthotropic conduction of the energy equation.
#[derive(Debug, Clone)]
pub(crate) struct Conduction {
    /// The interface faces, in the order of `faces`.
    face_list: Vec<u32>,
    /// The cells next to an interface, in the order of `cells`.
    cell_list: Vec<u32>,
    /// Those and the neighbours of their stencils.
    points: Vec<u32>,
    /// The boundary faces of their stencils.
    edges: Vec<u32>,
    /// The interface faces.
    pub faces: Vec<IFace>,
    /// Per interior face: the slot in `faces` (`u32::MAX`: none).
    pub slot: Vec<u32>,
    /// The report pairs.
    pub pairs: Vec<Pair>,
    /// The resistances of the `[interfaces]` entries.
    pub specs: Vec<Resistance>,
    cells: Vec<OneCell>,
    /// Per cell: its entry of `cells` (`u32::MAX`: none).
    cell_slot: Vec<u32>,
    /// The one-sided gradients of the last sweep (per entry of `cells`).
    grad: Vec<[f64; 3]>,
    /// The faces (interior or boundary) inside orthotropic regions with
    /// their cross vectors K S − k_n S, refreshed per outer iteration.
    pub cross: Vec<CrossFace>,
    /// Per interface face of the last correction: q |S| from P to N (W)
    /// and the face temperatures of the owner's and the neighbour's side.
    pub heat: Vec<f64>,
    pub t_o: Vec<f64>,
    pub t_n: Vec<f64>,
    /// Per boundary face: the heat flow into the domain that the cross
    /// terms add (W), of the last correction.
    pub boundary_cross: Vec<f64>,
    /// Host copies of the last sweep (the correction after the face
    /// assembly reads them).
    phi: Vec<f64>,
    g: [Vec<f64>; 3],
    bc: (Vec<f64>, Vec<f64>),
    n_interior: usize,
    /// The Robin conditions of the solid phase of the cycle-averaged loop
    /// (D204), per interface face: `None` keeps the face as it is.
    pub robin: Option<Vec<Option<RobinFace>>>,
}

/// A fluid–solid interface face of the solid phase of the cycle-averaged
/// loop (D204): the heat flow into the solid is Ḡ (T̄_ref − T_s*), T_s* the
/// solid cell's temperature at the face (the offset of the face and the
/// cross term of an orthotropic solid included), Ḡ the cycle mean of the
/// conductance of the fluid side, the contact and the solid half cell in
/// series. The face itself carries no conduction in the matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RobinFace {
    /// Ḡ (W/K).
    pub g: f64,
    /// T̄_ref (K).
    pub t_ref: f64,
    /// The solid cell is the owner of the face.
    pub solid_owner: bool,
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn axpy(a: f64, x: [f64; 3], y: [f64; 3]) -> [f64; 3] {
    [a * x[0] + y[0], a * x[1] + y[1], a * x[2] + y[2]]
}

fn inverse3(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let scale: f64 = m.iter().flatten().map(|v| v.abs()).fold(0.0, f64::max);
    if !det.is_finite() || det.abs() <= 1e-14 * scale * scale * scale {
        return None;
    }
    let inv = 1.0 / det;
    Some([
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv,
        ],
    ])
}

/// `all[at[k]] = v[k]`.
fn put(all: &mut [f64], at: &[u32], v: &[f64]) {
    for (&i, &x) in at.iter().zip(v) {
        all[i as usize] = x;
    }
}

impl Conduction {
    /// The interface faces of `mesh` between cells of different regions
    /// (`region` per cell, an index of `names`), with the `[interfaces]`
    /// entry of each face (`spec_of(f)`), the report pairs, and the
    /// one-sided stencils of their cells; `fixed` per boundary face: true
    /// where the face value is a fixed temperature or a convection
    /// condition (the stencil point is the face centroid, else its
    /// projection on the normal, as in the device's least squares).
    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    pub fn new(
        mesh: &Mesh,
        geo: &Geometry,
        disc: &foehncraft_fv::disc::Discretisation,
        region: &[u32],
        names: &[String],
        spec_of: &dyn Fn(usize) -> Option<usize>,
        specs: Vec<Resistance>,
        fixed: &[bool],
    ) -> Result<Self> {
        let ni = mesh.n_interior_faces();
        let nc = mesh.n_cells;
        let mut faces = Vec::new();
        let mut slot = vec![u32::MAX; ni];
        let mut pairs: Vec<(u32, u32, Pair)> = Vec::new();
        let xc = &geo.cell_centroid;
        for f in 0..ni {
            let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
            let (ro, rn) = (region[o], region[n]);
            if ro == rn {
                continue;
            }
            let (lo, hi) = (ro.min(rn), ro.max(rn));
            let pair = match pairs.iter().position(|p| p.0 == lo && p.1 == hi) {
                Some(i) => i,
                None => {
                    let name = if lo == 0 {
                        crate::cht::interface_name(&names[hi as usize])
                    } else {
                        format!(
                            "{}{}-{}",
                            crate::cht::INTERFACE,
                            names[lo as usize],
                            names[hi as usize]
                        )
                    };
                    pairs.push((
                        lo,
                        hi,
                        Pair {
                            name,
                            into: names[lo as usize].clone(),
                            from: names[hi as usize].clone(),
                        },
                    ));
                    pairs.len() - 1
                }
            };
            let (nrm, area) = geo.normal_area(f);
            let xf = geo.face_centroid[f];
            let rp = sub(xf, xc[o]);
            let rn_ = sub(xf, xc[n]);
            let dp = dot(rp, nrm);
            let dn = -dot(rn_, nrm);
            slot[f] = faces.len() as u32;
            faces.push(IFace {
                f: f as u32,
                o: o as u32,
                n: n as u32,
                area,
                normal: nrm,
                tp: axpy(-dp, nrm, rp),
                tn: axpy(dn, nrm, rn_),
                dp,
                dn,
                kvec: [disc.k.x[f], disc.k.y[f], disc.k.z[f]],
                dgeo: disc.dgeo[f],
                w: disc.weight[f],
                spec: spec_of(f),
                pair,
                owner_into: ro == lo,
                r_p: 0.0,
                r_c: 0.0,
                r_n: 0.0,
                a_p: [0.0; 3],
                a_n: [0.0; 3],
            });
        }
        // the one-sided stencils of the cells next to an interface
        let mut is_iface_cell = vec![false; nc];
        for fa in &faces {
            is_iface_cell[fa.o as usize] = true;
            is_iface_cell[fa.n as usize] = true;
        }
        let mut cells = Vec::new();
        for c in 0..nc {
            if !is_iface_cell[c] {
                continue;
            }
            let mut pts: Vec<(Point, [f64; 3], f64)> = Vec::new();
            let mut own = Vec::new();
            for (f, is_nb) in mesh.cell_face_iter(c) {
                if f < ni {
                    let other = if is_nb {
                        mesh.owner[f] as usize
                    } else {
                        mesh.neighbour[f] as usize
                    };
                    if slot[f] != u32::MAX {
                        own.push((slot[f], !is_nb));
                    } else {
                        let d = sub(xc[other], xc[c]);
                        pts.push((Point::Cell(other as u32), d, 1.0 / dot(d, d)));
                    }
                } else {
                    let d = sub(geo.face_centroid[f], xc[c]);
                    let d = if fixed[f - ni] {
                        d
                    } else {
                        let (nrm, _) = geo.normal_area(f);
                        let s = dot(d, nrm);
                        [s * nrm[0], s * nrm[1], s * nrm[2]]
                    };
                    pts.push((Point::Boundary((f - ni) as u32), d, 1.0 / dot(d, d)));
                }
            }
            let mut m = [[0.0; 3]; 3];
            for (_, d, w) in &pts {
                for i in 0..3 {
                    for j in 0..3 {
                        m[i][j] += w * d[i] * d[j];
                    }
                }
            }
            let pts = pts
                .into_iter()
                .map(|(p, d, w)| (p, d.map(|x| w * x)))
                .collect();
            cells.push(OneCell {
                c: c as u32,
                pts,
                fixed: m,
                faces: own,
            });
        }
        let nf = faces.len();
        let mut cell_slot = vec![u32::MAX; nc];
        for (i, oc) in cells.iter().enumerate() {
            cell_slot[oc.c as usize] = i as u32;
        }
        // what the corrections read: the interface faces and cells, the
        // cells and boundary faces of their stencils
        let face_list = faces.iter().map(|f| f.f).collect();
        let cell_list: Vec<u32> = cells.iter().map(|c| c.c).collect();
        let (mut points, mut edges) = (cell_list.clone(), Vec::new());
        for (p, _) in cells.iter().flat_map(|c| &c.pts) {
            match *p {
                Point::Cell(n) => points.push(n),
                Point::Boundary(fb) => edges.push(fb),
            }
        }
        for list in [&mut points, &mut edges] {
            list.sort_unstable();
            list.dedup();
        }
        Ok(Self {
            face_list,
            cell_list,
            points,
            edges,
            cell_slot,
            faces,
            slot,
            pairs: pairs.into_iter().map(|p| p.2).collect(),
            specs,
            grad: Vec::new(),
            cells,
            cross: Vec::new(),
            heat: vec![0.0; nf],
            t_o: vec![0.0; nf],
            t_n: vec![0.0; nf],
            boundary_cross: vec![0.0; mesh.n_boundary_faces()],
            phi: Vec::new(),
            g: [Vec::new(), Vec::new(), Vec::new()],
            bc: (Vec::new(), Vec::new()),
            n_interior: ni,
            robin: None,
        })
    }

    /// True when the energy equation needs the corrections (interfaces or
    /// orthotropic faces).
    pub fn is_active(&self) -> bool {
        !self.faces.is_empty() || !self.cross.is_empty()
    }

    /// The flux q |S| (W, from P to N) and the face temperatures of the two
    /// sides of interface face `i`, with the gradients `gp`, `gn`.
    #[inline]
    fn face(&self, i: usize, gp: [f64; 3], gn: [f64; 3]) -> (f64, f64, f64) {
        let fa = &self.faces[i];
        let tp = self.phi[fa.o as usize] + dot(gp, fa.tp);
        let tn = self.phi[fa.n as usize] + dot(gn, fa.tn);
        let cp = -dot(fa.a_p, gp);
        let cn = -dot(fa.a_n, gn);
        if let Some(r) = self.robin.as_ref().and_then(|r| r[i]) {
            // the solid phase of the cycle loop: the Robin pair on the
            // solid side, the face temperature of the solid side through
            // its half cell; the other side shows the same face value
            let (ts, rs) = if r.solid_owner {
                (tp + cp * fa.r_p, fa.r_p)
            } else {
                (tn - cn * fa.r_n, fa.r_n)
            };
            let q_in = r.g * (r.t_ref - ts);
            let tw = ts + rs * q_in / fa.area;
            let q_pn = if r.solid_owner { -q_in } else { q_in };
            return (q_pn, tw, tw);
        }
        let rt = fa.r_p + fa.r_c + fa.r_n;
        let q = (tp - tn + cp * fa.r_p + cn * fa.r_n) / rt;
        (q * fa.area, tp - fa.r_p * (q - cp), tn + fa.r_n * (q - cn))
    }

    /// What interface face `i` tells the gradient g of the cell on one of
    /// its sides (`own`: the owner's), with the gradient `g` of the cell
    /// across: a vector e and a value v with g·e = v.
    ///
    /// With r = x_f − x_P = δ n̂ + t (δ: the distance that R_P belongs to)
    /// the face temperature of that side,
    /// T_f = T_P + g·t − R_P (q − c_P), depends on g itself, through the
    /// offset t and the flux q. Put into the condition g·r = T_f − T_P of the
    /// least squares, with s = R_P/(R_P + R″_c + R_N) the share of the side
    /// in the series, it becomes
    ///
    ///   g·(δ n̂ + s t + (1 − s) R_P a_P) = s (T̃_N − c_N R_N − T_P).
    ///
    /// The side that carries the resistance (s → 1, the air at a metal wall)
    /// sees the temperature of the other one at x_f, the side that carries
    /// none (s → 0, the metal) the normal derivative alone: the wall
    /// tells it nothing about its tangential gradient. Taking T_f from the
    /// last gradient instead repeats that part of the gradient from pass to
    /// pass, and in a cell with walls on several sides it grew.
    #[inline]
    fn own_side(&self, i: usize, own: bool, g: [f64; 3]) -> ([f64; 3], f64) {
        let fa = &self.faces[i];
        let phi = |c: u32| self.phi[c as usize];
        // the own cell: normal part of r, offset, cross vector out of it,
        // resistance; and T̃ of the other side with its cross term
        let (n, t, a, r, me, other) = if own {
            let other = phi(fa.n) + dot(g, fa.tn) + dot(fa.a_n, g) * fa.r_n;
            (fa.dp, fa.tp, fa.a_p, fa.r_p, fa.o, other)
        } else {
            let other = phi(fa.o) + dot(g, fa.tp) - dot(fa.a_p, g) * fa.r_p;
            (-fa.dn, fa.tn, fa.a_n, -fa.r_n, fa.n, other)
        };
        let (s, to) = match self.robin.as_ref().and_then(|r| r[i]) {
            // (the reference temperature behind the Robin conductance)
            Some(x) if x.solid_owner == own => (r.abs() * x.g / fa.area, x.t_ref),
            // (the face temperature of the solid across)
            Some(x) => {
                let rs = if own { fa.r_n } else { fa.r_p };
                (1.0, other + rs * x.g / fa.area * (x.t_ref - other))
            }
            None => (r.abs() / (fa.r_p + fa.r_c + fa.r_n), other),
        };
        let e = axpy(n, fa.normal, axpy(s, t, a.map(|a| (1.0 - s) * r * a)));
        (e, s * (to - phi(me)))
    }

    /// The gradient of cell `c` (one-sided where it has a stencil).
    #[inline]
    fn grad_of(&self, cell_slot: &[u32], c: usize) -> [f64; 3] {
        match cell_slot.get(c) {
            Some(&s) if s != u32::MAX => self.grad[s as usize],
            _ => [self.g[0][c], self.g[1][c], self.g[2][c]],
        }
    }

    /// Replaces the device gradient `grad` of T in the interface cells by
    /// the one-sided gradient (§9.2), iterated `PASSES` times with the face
    /// temperatures from the last sweep's gradients.
    pub fn one_sided(
        &mut self,
        dev: &mut dyn FlowDevice,
        phi: Buf,
        grad: Buf3,
        bc_a: Buf,
        bc_b: Buf,
    ) -> Result<()> {
        const PASSES: usize = 3;
        // the interface cells, their neighbours and their boundary faces
        // alone (D498 stage D); the cross terms of orthotropic solids and a
        // rank of several read every cell
        let sparse = self.sparse(dev);
        if sparse {
            let nc = self.cell_slot.len();
            self.phi.resize(nc, 0.0);
            put(&mut self.phi, &self.points, &dev.gather(phi, &self.points)?);
            let g = dev.gather_kept(&grad.all(), &self.cell_list)?;
            for (all, v) in self.g.iter_mut().zip(&g) {
                all.resize(nc, 0.0);
                put(all, &self.cell_list, v);
            }
            let b = dev.gather_kept(&[bc_a, bc_b], &self.edges)?;
            let nb = self.boundary_cross.len();
            for (all, v) in [&mut self.bc.0, &mut self.bc.1].into_iter().zip(&b) {
                all.resize(nb, 0.0);
                put(all, &self.edges, v);
            }
        } else {
            self.phi = dev.download(phi)?;
            self.g = [
                dev.download(grad.x)?,
                dev.download(grad.y)?,
                dev.download(grad.z)?,
            ];
            self.bc = (dev.download(bc_a)?, dev.download(bc_b)?);
        }
        if self.cells.is_empty() {
            return Ok(());
        }
        let cell_slot = std::mem::take(&mut self.cell_slot);
        if self.grad.len() != self.cells.len() {
            self.grad = self
                .cells
                .iter()
                .map(|oc| {
                    let c = oc.c as usize;
                    [self.g[0][c], self.g[1][c], self.g[2][c]]
                })
                .collect();
        }
        // the part of the points that stay
        let still = hostloop::map(dev, self.cells.len(), |i| {
            let oc = &self.cells[i];
            let pc = self.phi[oc.c as usize];
            oc.pts.iter().fold([0.0; 3], |b, &(p, wd)| {
                let val = match p {
                    Point::Cell(n) => self.phi[n as usize],
                    Point::Boundary(fb) => {
                        let fb = fb as usize;
                        self.bc.0[fb] * pc + self.bc.1[fb]
                    }
                };
                axpy(val - pc, wd, b)
            })
        });
        for _ in 0..PASSES {
            self.grad = hostloop::map(dev, self.cells.len(), |i| {
                let oc = &self.cells[i];
                let (mut m, mut b) = (oc.fixed, still[i]);
                for &(s, own) in &oc.faces {
                    let fa = &self.faces[s as usize];
                    let g = self.grad_of(&cell_slot, if own { fa.n } else { fa.o } as usize);
                    let (e, v) = self.own_side(s as usize, own, g);
                    let w = 1.0 / dot(e, e).max(f64::MIN_POSITIVE);
                    for (r, mr) in m.iter_mut().enumerate() {
                        for (q, x) in mr.iter_mut().enumerate() {
                            *x += w * e[r] * e[q];
                        }
                    }
                    b = axpy(w * v, e, b);
                }
                // (a direction no point tells anything about gets no
                // gradient)
                let inv = inverse3(m).or_else(|| {
                    let more = 1e-6 * (m[0][0] + m[1][1] + m[2][2]);
                    for (r, mr) in m.iter_mut().enumerate() {
                        mr[r] += more;
                    }
                    inverse3(m)
                });
                inv.map_or([0.0; 3], |inv| inv.map(|r| dot(r, b)))
            });
        }
        self.cell_slot = cell_slot;
        if sparse {
            let g = [0, 1, 2].map(|d| self.grad.iter().map(|g| g[d]).collect::<Vec<f64>>());
            return dev.scatter_kept(&grad.all(), &self.cell_list, &[&g[0], &g[1], &g[2]]);
        }
        for (oc, g) in self.cells.iter().zip(&self.grad) {
            let c = oc.c as usize;
            for (d, v) in g.iter().enumerate() {
                self.g[d][c] = *v;
            }
        }
        dev.upload(grad.x, &self.g[0])?;
        dev.upload(grad.y, &self.g[1])?;
        dev.upload(grad.z, &self.g[2])?;
        Ok(())
    }

    /// The corrections read and write the interface cells and faces alone:
    /// no cross terms of orthotropic solids, one rank.
    fn sparse(&self, dev: &dyn FlowDevice) -> bool {
        self.cross.is_empty() && dev.comm().is_none()
    }

    /// Adds the corrections to the face constants `bf` of the face assembly
    /// (after it, with the gradients of [`Conduction::one_sided`]): the
    /// exact interface flux in place of the assembly's two-sided
    /// non-orthogonal part, and the cross terms of orthotropic regions.
    pub fn correct(&mut self, dev: &mut dyn FlowDevice, gamma: Buf, bf: Buf) -> Result<()> {
        let sparse = self.sparse(dev);
        // per interface face its Γ and its constant; of all faces only
        // where every one is read
        let (gam, mut on_faces, mut b) = if sparse {
            let mut v = dev.gather_kept(&[gamma, bf], &self.face_list)?.into_iter();
            let mut next = || v.next().unwrap_or_default();
            (next(), next(), Vec::new())
        } else {
            let (g, b) = (dev.download(gamma)?, dev.download(bf)?);
            let on = |v: &[f64]| self.face_list.iter().map(|&f| v[f as usize]).collect();
            let r: (Vec<f64>, Vec<f64>) = (on(&g), on(&b));
            (r.0, r.1, b)
        };
        let ni = self.n_interior;
        let cs = std::mem::take(&mut self.cell_slot);
        let terms = hostloop::map(dev, self.faces.len(), |i| {
            let fa = &self.faces[i];
            let (o, n, w) = (fa.o as usize, fa.n as usize, fa.w);
            let gp = self.grad_of(&cs, o);
            let gn = self.grad_of(&cs, n);
            let gf = [
                w * gp[0] + (1.0 - w) * gn[0],
                w * gp[1] + (1.0 - w) * gn[1],
                w * gp[2] + (1.0 - w) * gn[2],
            ];
            let g_f = gam[i] * fa.dgeo;
            let cp = -dot(fa.a_p, gp);
            let cn = -dot(fa.a_n, gn);
            // the exact flux minus the implicit part G (T_P − T_N), in
            // place of the assembly's −Γ k·∇T_f (G = Γ |S|²/(d·S) =
            // |S|/(R_P + R″_c + R_N) by the face conductivity)
            let add = g_f * (dot(gp, fa.tp) - dot(gn, fa.tn) + cp * fa.r_p + cn * fa.r_n)
                + gam[i] * dot(fa.kvec, gf);
            (add, self.face(i, gp, gn))
        });
        for (i, (add, (q, a, bb))) in terms.into_iter().enumerate() {
            on_faces[i] += add;
            self.heat[i] = q;
            self.t_o[i] = a;
            self.t_n[i] = bb;
        }
        for v in self.boundary_cross.iter_mut() {
            *v = 0.0;
        }
        if sparse {
            self.cell_slot = cs;
            return dev.scatter_kept(&[bf], &self.face_list, &[&on_faces]);
        }
        put(&mut b, &self.face_list, &on_faces);
        for cf in &self.cross {
            let f = cf.f as usize;
            let go = self.grad_of(&cs, cf.o as usize);
            if f < ni {
                // an interior face of one orthotropic region: −t·∇T_f with
                // the interpolated gradient
                let gn = self.grad_of(&cs, cf.n as usize);
                let gf = [
                    cf.w * go[0] + (1.0 - cf.w) * gn[0],
                    cf.w * go[1] + (1.0 - cf.w) * gn[1],
                    cf.w * go[2] + (1.0 - cf.w) * gn[2],
                ];
                b[f] -= dot(cf.t, gf);
            } else {
                // a boundary face: with the weight (1 − a) of its face
                // value, as the assembly's non-orthogonal part
                let fb = f - ni;
                let x = (1.0 - self.bc.0[fb]) * dot(cf.t, go);
                b[f] -= x;
                self.boundary_cross[fb] = x;
            }
        }
        self.cell_slot = cs;
        dev.upload(bf, &b)?;
        Ok(())
    }

    /// The heat flow (W) of the last correction into the cells with
    /// `member` true through the interface faces to the other cells.
    pub fn heat_into(&self, member: &[bool]) -> f64 {
        use foehncraft_core::exact::ExactSumIter as _;
        self.faces
            .iter()
            .zip(&self.heat)
            .map(|(fa, &q)| {
                let (o, n) = (
                    member.get(fa.o as usize) == Some(&true),
                    member.get(fa.n as usize) == Some(&true),
                );
                match (o, n) {
                    (true, false) => -q,
                    (false, true) => q,
                    _ => 0.0,
                }
            })
            .exact_sum()
    }

    /// The heat flows and face temperatures of the interface faces from
    /// the temperature `phi` after the solve (with the gradients of the
    /// last sweep), so that the report is not one solve behind.
    pub fn settle(&mut self, dev: &mut dyn FlowDevice, phi: Buf) -> Result<()> {
        if self.faces.is_empty() {
            return Ok(());
        }
        if self.sparse(dev) {
            self.phi.resize(self.cell_slot.len(), 0.0);
            put(
                &mut self.phi,
                &self.cell_list,
                &dev.gather(phi, &self.cell_list)?,
            );
        } else {
            self.phi = dev.download(phi)?;
        }
        let cs = std::mem::take(&mut self.cell_slot);
        for i in 0..self.faces.len() {
            let fa = &self.faces[i];
            let gp = self.grad_of(&cs, fa.o as usize);
            let gn = self.grad_of(&cs, fa.n as usize);
            let (q, a, b) = self.face(i, gp, gn);
            self.heat[i] = q;
            self.t_o[i] = a;
            self.t_n[i] = b;
        }
        self.cell_slot = cs;
        Ok(())
    }

    /// The Robin sources of the solid phase (D204) per solid cell of a
    /// Robin face: (cell, the explicit heat flow Ḡ (T̄_ref − δT) (W) with
    /// δT the offset and cross term of the face from the last sweep's
    /// gradient, Ḡ (W/K) on the diagonal).
    pub fn robin_sources(&self) -> Vec<(u32, f64, f64)> {
        let Some(rb) = self.robin.as_ref() else {
            return Vec::new();
        };
        let cs = &self.cell_slot;
        let mut out = Vec::new();
        for (fa, r) in self.faces.iter().zip(rb) {
            let Some(r) = r else { continue };
            // T_s* − T_P: the offset and the cross term (−a·∇T r on the
            // owner's side, +a·∇T r on the neighbour's, as in `face`)
            let (c, off, a, rr) = if r.solid_owner {
                (fa.o, fa.tp, fa.a_p, -fa.r_p)
            } else {
                (fa.n, fa.tn, fa.a_n, fa.r_n)
            };
            let g = if self.phi.is_empty() {
                [0.0; 3]
            } else {
                self.grad_of(cs, c as usize)
            };
            let dt = dot(g, off) + dot(a, g) * rr;
            out.push((c, r.g * (r.t_ref - dt), r.g));
        }
        out
    }

    /// Per interface face of the last solve: (area, the conductance
    /// |S|/(R_P + R″_c + R_N) (W/K), the conductance of the fluid side
    /// |S|/R_fluid (W/K), the heat flow into the solid (W), the solid
    /// cell's temperature at the face T_s* (K), the face temperature on
    /// the solid side (K)), for the fluid–solid faces with `Some`; `fluid`
    /// tells per face whether the owner is the fluid (`None`: two solids).
    pub fn face_states(&self, fluid_owner: &[Option<bool>]) -> Vec<Option<[f64; 6]>> {
        self.faces
            .iter()
            .enumerate()
            .zip(fluid_owner)
            .map(|((i, fa), fo)| {
                let fo = (*fo)?;
                let rt = fa.r_p + fa.r_c + fa.r_n;
                let (q_in, tw, rs, rf) = if fo {
                    (self.heat[i], self.t_n[i], fa.r_n, fa.r_p)
                } else {
                    (-self.heat[i], self.t_o[i], fa.r_p, fa.r_n)
                };
                let ts = tw - rs * q_in / fa.area;
                Some([fa.area, fa.area / rt, fa.area / rf, q_in, ts, tw])
            })
            .collect()
    }

    /// The two regions of each report pair, in the order of
    /// [`Conduction::report`]: `[into, from]`.
    pub fn report_regions(&self) -> Vec<[String; 2]> {
        self.pairs
            .iter()
            .map(|p| [p.into.clone(), p.from.clone()])
            .collect()
    }

    /// The face temperatures and heat flows of the last solve, per
    /// report pair: (name, heat flow into the pair's `into` region (W),
    /// area, area-mean face temperature on that side).
    pub fn report(&self) -> Vec<(String, f64, f64, f64)> {
        let mut out: Vec<(String, f64, f64, f64)> = self
            .pairs
            .iter()
            .map(|p| (p.name.clone(), 0.0, 0.0, 0.0))
            .collect();
        for (i, fa) in self.faces.iter().enumerate() {
            let r = &mut out[fa.pair];
            // q from P to N: into the owner's side is −q
            let (q, t) = if fa.owner_into {
                (-self.heat[i], self.t_o[i])
            } else {
                (self.heat[i], self.t_n[i])
            };
            r.1 += q;
            r.2 += fa.area;
            r.3 += t * fa.area;
        }
        for r in &mut out {
            if r.2 > 0.0 {
                r.3 /= r.2;
            }
        }
        out
    }
}

/// A face inside an orthotropic region with its cross vector.
#[derive(Debug, Clone)]
pub(crate) struct CrossFace {
    /// The face, its owner and (interior faces) neighbour.
    pub f: u32,
    pub o: u32,
    pub n: u32,
    /// The owner weight of the gradient interpolation.
    pub w: f64,
    /// t = K S − (n̂·K·n̂) S (W/K per unit gradient).
    pub t: [f64; 3],
}
