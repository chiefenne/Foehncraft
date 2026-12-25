//! The dense flow of the parcels (sugar drying, variant B): the
//! multiphase particle-in-cell method (Andrews and O'Rourke 1996; Snider
//! 2001). `[spray.dense]` adds to the parcels what a crowd of particles
//! feels beside the gas: the stress near close packing and the loss of the
//! velocity fluctuations by collisions. The laws are those of
//! `foehncraft_kernels::dense_bed`; the numerics are our own.
//!
//! **Solids share.** Every parcel shares its volume among the nodes of the
//! tetrahedron it lies in (the decomposition of `foehncraft_mesh::locate`:
//! apex of the cell, fan point of a face, two mesh points) by its
//! barycentric weights, and every node hands its amount to the cells
//! around it in the proportion in which a uniform bed would have filled
//! it ([`Deposit`]). The share φ then changes smoothly as a parcel crosses
//! a face, a uniform bed gives a uniform φ, and no volume is lost.
//!
//! **Exchange with the gas.** The parcels of a cell give their momentum,
//! heat and vapour to the cells their volume is shared among, with the same
//! shares, and see the gas averaged with them (the form of
//! [`crate::spreading`], which books both sides alike). The force on the gas
//! then follows the smooth φ; given to the own cell it would follow the
//! number of parcels there, 30 % of noise with ten parcels per cell. Each
//! share meets the gas of the cell it goes to
//! (`Spreading::feel_own_gas`); the parcel feels the sum.
//!
//! **Stress.** With φ* the share at the end of the next step if the
//! particles went on with their mean velocity, the new share obeys
//!
//! ```text
//! φ = φ* + Δt² ∇·( ∇τ(φ) / ρ_p ),
//! ```
//!
//! the implicit Euler step of the particle momentum −∇τ/(ρ_p φ) in the
//! continuity of the particles. τ(φ) is unbounded at close packing, so the
//! solution never reaches it, whatever Δt. The equation is solved for τ by
//! Newton's method (φ is a concave function of τ, so the iterates approach
//! the root from one side) with conjugate gradients inside. The faces give
//! the velocity change −Δt ∇τ/(ρ_p φ) with the share φ at the face, the mean
//! of its two cells; a parcel takes the field that is linear in its cell
//! and has these face values. No solids pass a wall; an outlet has τ = 0.
//!
//! The stress is a pair of equal and opposite forces between two cells, so
//! only the walls may change the momentum of the bed. The field alone does
//! not see to that (the parcels of a cell do not sit where its faces assume
//! them): what a cell lacks against −Δt Σ τ_f A_f over its faces is given to
//! the parcels with the weights of the solids share. τ_f is the value that
//! accelerates the two sides of the face alike, so the stress of a full cell
//! does not throw the few particles of an empty neighbour.
//! The parcels are not displaced: they move with the new velocity in the
//! next step, through the tracking with its walls and datums.
//!
//! **Collisions.** The velocity of each parcel about the mean of its cell
//! decays by Haff's law; momentum is kept. The kinetic energy that is lost
//! is not booked as heat (0.5 J/kg at 1 m/s).
//!
//! **Not in the model:** static friction between the particles (a heap
//! flows until it is level), and contact conduction.
//!
//! All sums run in the order of the parcel identities and of the cells, so
//! the bits depend neither on the threads nor on the storage order (D93).

use crate::config::{BoundaryMode, DenseFlow};
use crate::spray::{BoundaryRule, Env, Parcels};
use foehncraft_kernels::dense_bed as bed;
use foehncraft_mesh::locate::Position;
use rayon::prelude::*;

/// The most Newton steps of the stress.
const MAX_NEWTON: u32 = 40;
/// The most conjugate-gradient steps of one Newton step.
const MAX_CG: u32 = 2000;
/// The largest error of φ the stress is solved to.
const TOLERANCE: f64 = 1e-5;
/// The share below which a cell holds no crowd.
const DILUTE: f64 = 1e-9;

/// A parcel to share: cell, identity, position, volume.
pub(crate) type Share = (u32, u64, [f64; 3], f64);
/// The nodes of a parcel with their weights.
type Weights = [(u32, f64); 4];

/// The weights that share the volume of a parcel among the cells around it
/// (module documentation), and the face data of the stress on one mesh.
pub struct Deposit {
    volume: Vec<f64>,
    centroid: Vec<[f64; 3]>,
    n_cells: usize,
    n_faces: usize,
    /// Per node (cells, faces, mesh points) the cells it hands its amount
    /// to, with their shares (they add up to one).
    ptr: Vec<u32>,
    cells: Vec<u32>,
    share: Vec<f64>,
    /// |A|²/(A · d) per face: between the cell centres, or from the centre
    /// to an open boundary face; 0 at a wall.
    conduct: Vec<f64>,
}

impl Deposit {
    /// The weights on the mesh of `env`; the parcels leave through the
    /// boundaries with the `escape` rule and through no other.
    pub fn new(env: &Env, rules: &[BoundaryRule]) -> Self {
        let (m, geo) = (env.mesh, env.geo);
        let (nc, nf) = (m.n_cells, m.n_faces());
        // the volume each (node, cell) pair gets from a uniform bed: a
        // quarter of every tetrahedron of the cell at the node
        let mut at: Vec<(u32, u32, f64)> = Vec::new();
        for c in 0..nc {
            for &k in &m.cell_faces[m.cell_ptr[c] as usize..m.cell_ptr[c + 1] as usize] {
                let f = face_index(k);
                let nodes = m.face(f);
                for e in 0..nodes.len() {
                    let t = env.loc.tet_nodes(c, f, e);
                    let v = 0.25 * tet_volume(&t.1).abs();
                    at.extend(t.0.iter().map(|&n| (n as u32, c as u32, v)));
                }
            }
        }
        at.sort_by_key(|a| (a.0, a.1));
        let n_nodes = nc + nf + m.points.len();
        let mut ptr = vec![0u32; n_nodes + 1];
        let mut cells: Vec<u32> = Vec::new();
        let mut share: Vec<f64> = Vec::new();
        let mut i = 0;
        for n in 0..n_nodes {
            let first = cells.len();
            let mut total = 0.0;
            while i < at.len() && at[i].0 as usize == n {
                let (_, c, v) = at[i];
                total += v;
                if cells.len() > first && cells.last() == Some(&c) {
                    let k = share.len() - 1;
                    share[k] += v;
                } else {
                    cells.push(c);
                    share.push(v);
                }
                i += 1;
            }
            for s in &mut share[first..] {
                *s /= total;
            }
            ptr[n + 1] = cells.len() as u32;
        }
        let ni = m.neighbour.len();
        let conduct = (0..nf)
            .map(|f| {
                let a = geo.face_area[f];
                let x = geo.cell_centroid[m.owner[f] as usize];
                let y = if f < ni {
                    geo.cell_centroid[m.neighbour[f] as usize]
                } else if m
                    .boundary_of(f)
                    .is_some_and(|b| rules[b].mode == BoundaryMode::Escape)
                {
                    geo.face_centroid[f]
                } else {
                    return 0.0;
                };
                let ad: f64 = (0..3).map(|k| a[k] * (y[k] - x[k])).sum();
                dot(a, a) / ad.max(1e-300)
            })
            .collect();
        Self {
            volume: geo.cell_volume.clone(),
            centroid: geo.cell_centroid.clone(),
            n_cells: nc,
            n_faces: nf,
            ptr,
            cells,
            share,
            conduct,
        }
    }

    /// True when the weights belong to the mesh of `env` (its cells did
    /// not move).
    pub fn is_for(&self, env: &Env) -> bool {
        self.volume == env.geo.cell_volume && self.centroid == env.geo.cell_centroid
    }

    /// The four nodes a point of cell `c` shares its amount among, with
    /// their weights (at the apex of the cell when it is in no tetrahedron
    /// of the cell).
    fn weights(&self, env: &Env, c: u32, x: [f64; 3]) -> Weights {
        let Some(Position {
            cell, face, edge, ..
        }) = env.loc.position_in(c as usize, x)
        else {
            return [(c, 1.0), (c, 0.0), (c, 0.0), (c, 0.0)];
        };
        let (n, p) = env.loc.tet_nodes(cell, face, edge);
        let mut w = [0.0; 4];
        for (k, wk) in w.iter_mut().enumerate() {
            let mut q = p;
            q[k] = x;
            *wk = tet_volume(&q);
        }
        let v = tet_volume(&p);
        // (a point on a face can lie outside by round-off)
        let w = w.map(|w| (w / v).clamp(0.0, 1.0));
        let s: f64 = w.iter().sum();
        std::array::from_fn(|k| (n[k] as u32, w[k] / s))
    }

    /// Shares the amounts `q` of points (cell, position) among the cells:
    /// Σ over the cells is Σ q. The points are summed in their order.
    pub fn spread<const N: usize>(
        &self,
        env: &Env,
        points: &[(u32, [f64; 3])],
        q: &[[f64; N]],
    ) -> Vec<[f64; N]> {
        self.spread_with(&self.weights_of(env, points), q)
    }

    /// The weights of points (cell, position).
    fn weights_of(&self, env: &Env, points: &[(u32, [f64; 3])]) -> Vec<Weights> {
        points
            .par_iter()
            .map(|&(c, x)| self.weights(env, c, x))
            .collect()
    }

    /// [`Self::spread`] with the weights at hand.
    fn spread_with<const N: usize>(&self, w: &[Weights], q: &[[f64; N]]) -> Vec<[f64; N]> {
        let mut node = vec![[0.0; N]; self.ptr.len() - 1];
        for (w, q) in w.iter().zip(q) {
            for &(n, w) in w {
                for (a, b) in node[n as usize].iter_mut().zip(q) {
                    *a += w * b;
                }
            }
        }
        let mut out = vec![[0.0; N]; self.n_cells];
        for (n, a) in node.iter().enumerate() {
            if a.iter().all(|x| *x == 0.0) {
                continue;
            }
            for i in self.ptr[n] as usize..self.ptr[n + 1] as usize {
                let s = self.share[i];
                for (o, a) in out[self.cells[i] as usize].iter_mut().zip(a) {
                    *o += s * a;
                }
            }
        }
        out
    }

    /// The mean of the cell values `q` over the cells each point shares its
    /// amount among: the transpose of [`Self::spread_with`].
    fn gather(&self, w: &[Weights], q: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let node: Vec<[f64; 3]> = (0..self.ptr.len() - 1)
            .into_par_iter()
            .map(|n| {
                let mut a = [0.0; 3];
                for i in self.ptr[n] as usize..self.ptr[n + 1] as usize {
                    for (a, q) in a.iter_mut().zip(&q[self.cells[i] as usize]) {
                        *a += self.share[i] * q;
                    }
                }
                a
            })
            .collect();
        w.par_iter()
            .map(|w| std::array::from_fn(|k| w.iter().map(|&(n, w)| w * node[n as usize][k]).sum()))
            .collect()
    }

    /// The weights of the exchange with the gas (module documentation) for
    /// the parcels (cell, identity, position, volume): per cell with parcels
    /// the cells that take part, ascending, with their shares.
    pub(crate) fn exchange(&self, env: &Env, mut v: Vec<Share>) -> Vec<(u32, Vec<u32>, Vec<f64>)> {
        v.sort_unstable_by_key(|x| (x.0, x.1));
        let groups: Vec<&[Share]> = v.chunk_by(|a, b| a.0 == b.0).collect();
        let merge = |mut a: Vec<(u32, f64)>| -> Vec<(u32, f64)> {
            // (stable: the sums run in the order of the identities)
            a.sort_by_key(|x| x.0);
            let mut out: Vec<(u32, f64)> = Vec::new();
            for (n, w) in a {
                match out.last_mut() {
                    Some(l) if l.0 == n => l.1 += w,
                    _ => out.push((n, w)),
                }
            }
            out
        };
        groups
            .par_iter()
            .map(|g| {
                let total: f64 = g.iter().map(|x| x.3).sum();
                let nodes = merge(
                    g.iter()
                        .flat_map(|&(c, _, x, q)| {
                            self.weights(env, c, x).map(|(n, w)| (n, w * q / total))
                        })
                        .collect(),
                );
                let cells = merge(
                    nodes
                        .iter()
                        .flat_map(|&(n, w)| {
                            (self.ptr[n as usize] as usize..self.ptr[n as usize + 1] as usize)
                                .map(move |i| (self.cells[i], w * self.share[i]))
                        })
                        .filter(|x| x.1 > 0.0)
                        .collect(),
                );
                let (cells, shares) = cells.into_iter().unzip();
                (g[0].0, cells, shares)
            })
            .collect()
    }

    /// The solids volume per cell (m³; the cells that hold any, ascending)
    /// of the particle volumes `v` (cell, identity, position, volume), in
    /// any order.
    pub fn solids(&self, env: &Env, mut v: Vec<Share>) -> Vec<(u32, f64)> {
        v.sort_unstable_by_key(|x| x.1);
        let points: Vec<(u32, [f64; 3])> = v.iter().map(|x| (x.0, x.2)).collect();
        let q: Vec<[f64; 1]> = v.iter().map(|x| [x.3]).collect();
        self.spread(env, &points, &q)
            .iter()
            .enumerate()
            .filter(|(_, x)| x[0] > 0.0)
            .map(|(c, x)| (c as u32, x[0]))
            .collect()
    }
}

/// What the dense flow did in one step.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct DenseStep {
    /// What the stress adds to the momentum of the parcels (kg m/s).
    pub impulse: [f64; 3],
    /// The impulse the walls and the outlets gave the particles through the
    /// stress, −Δt Σ τ A over the boundary faces (kg m/s): equal to
    /// `impulse`.
    pub reaction: [f64; 3],
    /// Largest solids share at the end of the step.
    pub solids_max: f64,
    /// Largest particle stress (Pa).
    pub stress_max: f64,
    /// Kinetic energy the collisions took (J).
    pub collision_loss: f64,
    /// Newton steps and conjugate-gradient steps of the stress.
    pub newton: u32,
    /// See `newton`.
    pub cg: u32,
    /// The stress was not solved to its tolerance.
    pub unconverged: bool,
}

/// The collisions and the stress of the parcels `p` over the step `dt` that
/// has just ended: changes their velocities. `mass` is the mass of each
/// parcel, `planar` a case in the x-y plane.
pub fn step(
    p: &mut Parcels,
    mass: &[f64],
    env: &Env,
    dep: &Deposit,
    cfg: &DenseFlow,
    planar: bool,
    dt: f64,
) -> DenseStep {
    let mut out = DenseStep::default();
    let n = p.len();
    if n == 0 || dt <= 0.0 {
        return out;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by_key(|&i| p.id[i]);
    let vol = |p: &Parcels, i: usize| p.count[i] * std::f64::consts::PI / 6.0 * p.d[i].powi(3);
    let points: Vec<(u32, [f64; 3])> = order.iter().map(|&i| (p.cell[i], p.x[i])).collect();
    // the solids share where the parcels are: the collisions
    let volumes: Vec<[f64; 1]> = order.iter().map(|&i| [vol(p, i)]).collect();
    let weights = dep.weights_of(env, &points);
    let phi: Vec<f64> = dep
        .spread_with(&weights, &volumes)
        .iter()
        .zip(&dep.volume)
        .map(|(a, v)| a[0] / v)
        .collect();
    out.solids_max = phi.iter().copied().fold(0.0, f64::max);
    out.collision_loss = collide(p, mass, &order, &phi, cfg, planar, dt);
    // volume, mass and volume flux of the particles per cell
    let q: Vec<[f64; 5]> = order
        .iter()
        .map(|&i| {
            let (v, u) = (vol(p, i), p.v[i]);
            [v, mass[i], v * u[0], v * u[1], v * u[2]]
        })
        .collect();
    let s = dep.spread_with(&weights, &q);
    let field = Stress::solve(env, dep, cfg, &s, dt);
    out.newton = field.newton;
    out.cg = field.cg;
    out.unconverged = field.unconverged;
    out.stress_max = field.tau.iter().copied().fold(0.0, f64::max);
    // the velocity change of the parcels: linear in each cell
    let mut used: Vec<u32> = p.cell.clone();
    used.sort_unstable();
    used.dedup();
    let fit: Vec<Option<LinearField>> = used
        .par_iter()
        .map(|&c| LinearField::of(env, c as usize, &field.speed))
        .collect();
    let of: Vec<Option<&LinearField>> = {
        let mut v = vec![None; dep.n_cells];
        for (c, f) in used.iter().zip(&fit) {
            v[*c as usize] = f.as_ref();
        }
        v
    };
    let mut dv: Vec<[f64; 3]> = order
        .par_iter()
        .map(|&i| of[p.cell[i] as usize].map_or([0.0; 3], |f| f.at(p.x[i])))
        .collect();
    // what every cell lacks against the stress on its faces
    let given: Vec<[f64; 3]> = order
        .iter()
        .zip(&dv)
        .map(|(&i, u)| u.map(|u| mass[i] * u))
        .collect();
    let given = dep.spread_with(&weights, &given);
    let lack: Vec<[f64; 3]> = (0..dep.n_cells)
        .map(|c| {
            let m = s[c][1];
            if m > 0.0 {
                std::array::from_fn(|k| (field.impulse[c][k] - given[c][k]) / m)
            } else {
                [0.0; 3]
            }
        })
        .collect();
    for (u, l) in dv.iter_mut().zip(dep.gather(&weights, &lack)) {
        for (u, l) in u.iter_mut().zip(l) {
            *u += l;
        }
    }
    for (&i, u) in order.iter().zip(&dv) {
        for k in 0..3 {
            p.v[i][k] += u[k];
            out.impulse[k] += mass[i] * u[k];
        }
    }
    out.reaction = field.reaction;
    out
}

/// The collisions of the particles of each cell: the velocities about
/// their mean (by mass) shrink by Haff's law. Returns the kinetic energy
/// that is lost (J).
fn collide(
    p: &mut Parcels,
    mass: &[f64],
    order: &[usize],
    phi: &[f64],
    cfg: &DenseFlow,
    planar: bool,
    dt: f64,
) -> f64 {
    let mut by: Vec<(u32, u32)> = order
        .iter()
        .enumerate()
        .map(|(k, &i)| (p.cell[i], k as u32))
        .collect();
    by.sort_unstable();
    let mut lost = 0.0;
    let dims = if planar { 2.0 } else { 3.0 };
    for g in by.chunk_by(|a, b| a.0 == b.0) {
        let ix = || g.iter().map(|x| order[x.1 as usize]);
        if g.len() < 2 {
            continue;
        }
        let (mut m, mut mv, mut v3, mut v2) = (0.0, [0.0; 3], 0.0, 0.0);
        for i in ix() {
            m += mass[i];
            for k in 0..3 {
                mv[k] += mass[i] * p.v[i][k];
            }
            let d = p.d[i];
            v3 += p.count[i] * d * d * d;
            v2 += p.count[i] * d * d;
        }
        if !(m > 0.0 && v2 > 0.0) {
            continue;
        }
        let mean = mv.map(|x| x / m);
        let e: f64 = ix()
            .map(|i| {
                let w: [f64; 3] = std::array::from_fn(|k| p.v[i][k] - mean[k]);
                mass[i] * dot(w, w)
            })
            .sum();
        let sigma = (e / (dims * m)).sqrt();
        let f = bed::damping_factor(
            sigma,
            dt,
            v3 / v2,
            cfg.restitution,
            phi[g[0].0 as usize],
            cfg.close_packing,
        );
        lost += 0.5 * e * (1.0 - f * f);
        for i in ix().collect::<Vec<_>>() {
            for k in 0..3 {
                p.v[i][k] = mean[k] + (p.v[i][k] - mean[k]) * f;
            }
        }
    }
    lost
}

/// The solved stress.
struct Stress {
    /// τ per cell (Pa).
    tau: Vec<f64>,
    /// The normal velocity change of the particles per face, out of the
    /// owner (m/s).
    speed: Vec<f64>,
    /// The impulse of the stress on the particles of each cell (kg m/s).
    impulse: Vec<[f64; 3]>,
    /// The part of the boundary faces in it.
    reaction: [f64; 3],
    newton: u32,
    cg: u32,
    unconverged: bool,
}

impl Stress {
    /// The stress of the particles with the volume, the mass and the volume
    /// flux `s` per cell over the coming step `dt` (module documentation).
    fn solve(env: &Env, dep: &Deposit, cfg: &DenseFlow, s: &[[f64; 5]], dt: f64) -> Self {
        let m = env.mesh;
        let (nc, nf, ni) = (dep.n_cells, dep.n_faces, m.neighbour.len());
        let vol = &dep.volume;
        let area = &env.geo.face_area;
        // φ* from the mean motion of the particles
        let mut star: Vec<f64> = s.iter().map(|x| x[0]).collect();
        for f in 0..nf {
            let o = m.owner[f] as usize;
            let j = |c: usize| (0..3).map(|k| s[c][2 + k] * area[f][k]).sum::<f64>() / vol[c];
            if f < ni {
                let n = m.neighbour[f] as usize;
                let q = 0.5 * (j(o) + j(n)) * dt;
                star[o] -= q;
                star[n] += q;
            } else if dep.conduct[f] > 0.0 {
                star[o] -= (j(o) * dt).max(0.0);
            }
        }
        for x in &mut star {
            *x = x.max(0.0);
        }
        // Δt² |A|²/(A·d) / ρ_p per face
        let rho = |c: usize| {
            if s[c][0] > 0.0 {
                s[c][1] / s[c][0]
            } else {
                0.0
            }
        };
        let k: Vec<f64> = (0..nf)
            .map(|f| {
                let g = dep.conduct[f];
                if g == 0.0 {
                    return 0.0;
                }
                let o = m.owner[f] as usize;
                let r = if f < ni {
                    let n = m.neighbour[f] as usize;
                    // (the density of the particles there: one of the two
                    // cells may hold none)
                    let w = s[o][0] + s[n][0];
                    if w > 0.0 {
                        (s[o][1] + s[n][1]) / w
                    } else {
                        0.0
                    }
                } else {
                    rho(o)
                };
                if r > 0.0 { dt * dt * g / r } else { 0.0 }
            })
            .collect();
        let mut sys = System {
            m,
            k: &k,
            diag: vec![0.0; nc],
        };
        for f in 0..nf {
            sys.diag[m.owner[f] as usize] += k[f];
            if f < ni {
                sys.diag[m.neighbour[f] as usize] += k[f];
            }
        }
        let law = Law::of(cfg);
        // start: the stress of φ* itself where it is below close packing
        let mut tau: Vec<f64> = (0..nc)
            .map(|c| law.tau((star[c] / vol[c]).clamp(1e-3 * TOLERANCE, 0.98 * law.cp)))
            .collect();
        // (an empty cell keeps a share far below the tolerance)
        let floor = law.tau(1e-3 * TOLERANCE);
        let (mut newton, mut cg, mut unconverged) = (0, 0, true);
        while newton < MAX_NEWTON {
            // R = V φ(τ) + L τ − V φ*
            let lt = sys.apply(&tau);
            let fs: Vec<(f64, f64)> = tau.par_iter().map(|&t| law.inverse(t)).collect();
            let r: Vec<f64> = (0..nc)
                .map(|c| star[c] - vol[c] * fs[c].0 - lt[c])
                .collect();
            let worst = (0..nc)
                .map(|c| (r[c] / vol[c]).abs())
                .fold(0.0f64, f64::max);
            if worst < TOLERANCE {
                unconverged = false;
                break;
            }
            newton += 1;
            let d: Vec<f64> = (0..nc)
                .map(|c| (vol[c] * fs[c].1).max(1e-12 * sys.diag[c]))
                .collect();
            let (x, its) = sys.conjugate_gradients(&d, &r, (0.1 * TOLERANCE / worst).min(1e-2));
            cg += its;
            for (t, x) in tau.iter_mut().zip(&x) {
                *t = (*t + x).max(0.01 * *t).max(floor);
            }
        }
        // the parts of the distance between the centres on either side of an
        // interior face
        let geo = env.geo;
        let parts = |f: usize, o: usize, n: usize| {
            let along = |c: usize| {
                let (x, y) = (geo.cell_centroid[c], geo.face_centroid[f]);
                dot(area[f], [y[0] - x[0], y[1] - x[1], y[2] - x[2]]).abs()
            };
            let (a, b) = (along(o), along(n));
            (a / (a + b), b / (a + b))
        };
        let speed = (0..nf)
            .map(|f| {
                if k[f] == 0.0 {
                    return 0.0;
                }
                let o = m.owner[f] as usize;
                // the volume pushed through the face, over the share there
                let (phi, tn) = if f < ni {
                    let n = m.neighbour[f] as usize;
                    let (a, b) = parts(f, o, n);
                    (a * s[o][0] / vol[o] + b * s[n][0] / vol[n], tau[n])
                } else {
                    (s[o][0] / vol[o], 0.0)
                };
                if phi <= DILUTE {
                    return 0.0;
                }
                k[f] * (tau[o] - tn) / (dt * phi * dot(area[f], area[f]).sqrt())
            })
            .collect();
        // −Δt Σ τ_f A_f
        let mut impulse = vec![[0.0; 3]; nc];
        let mut reaction = [0.0; 3];
        for f in 0..nf {
            let o = m.owner[f] as usize;
            if f < ni {
                let n = m.neighbour[f] as usize;
                let (a, b) = parts(f, o, n);
                let (a, b) = (a * s[o][1] / vol[o], b * s[n][1] / vol[n]);
                if a + b > 0.0 {
                    let t = dt * (tau[o] * b + tau[n] * a) / (a + b);
                    for i in 0..3 {
                        impulse[o][i] -= t * area[f][i];
                        impulse[n][i] += t * area[f][i];
                    }
                }
            } else if dep.conduct[f] == 0.0 && s[o][1] > 0.0 {
                for i in 0..3 {
                    let q = dt * tau[o] * area[f][i];
                    impulse[o][i] -= q;
                    reaction[i] -= q;
                }
            }
        }
        Self {
            tau,
            speed,
            impulse,
            reaction,
            newton,
            cg,
            unconverged,
        }
    }
}

/// The stress law with its inverse.
struct Law {
    cp: f64,
    ps: f64,
    beta: f64,
}

impl Law {
    fn of(c: &DenseFlow) -> Self {
        Self {
            cp: c.close_packing,
            ps: c.stress_constant,
            beta: c.stress_exponent,
        }
    }

    fn tau(&self, phi: f64) -> f64 {
        bed::stress(phi, self.cp, self.ps, self.beta)
    }

    /// φ and dφ/dτ at the stress `t`: the root of P_s φ^β = t (φ_cp − φ)
    /// by Newton steps on ln φ kept in a bracket.
    fn inverse(&self, t: f64) -> (f64, f64) {
        if t <= 0.0 {
            return (0.0, 0.0);
        }
        let (mut lo, mut hi) = (0.0, self.cp);
        // the root of either limit is above it; their smaller one starts
        let mut x = (t * self.cp / self.ps)
            .powf(1.0 / self.beta)
            .min(self.cp * t / (t + self.ps * self.cp.powf(self.beta - 1.0)));
        for _ in 0..60 {
            let p = self.ps * x.powf(self.beta);
            let g = p - t * (self.cp - x);
            if g > 0.0 {
                hi = x;
            } else {
                lo = x;
            }
            let mut y = x - g / (self.beta * p / x + t);
            if !(y > lo && y < hi) {
                y = 0.5 * (lo + hi);
            }
            let done = (y - x).abs() <= 1e-14 * self.cp;
            x = y;
            if done {
                break;
            }
        }
        (
            x,
            1.0 / bed::stress_slope(x, self.cp, self.ps, self.beta).max(1e-300),
        )
    }
}

/// The matrix of the faces, Σ_f k_f (τ_c − τ_n), with τ = 0 behind an open
/// boundary.
struct System<'a> {
    m: &'a foehncraft_mesh::Mesh,
    k: &'a [f64],
    diag: Vec<f64>,
}

/// Cells per piece of the parallel sums (fixed, so that the sums do not
/// depend on the threads).
const PIECE: usize = 4096;

fn inner(a: &[f64], b: &[f64]) -> f64 {
    let s: Vec<f64> = a
        .par_chunks(PIECE)
        .zip(b.par_chunks(PIECE))
        .map(|(a, b)| a.iter().zip(b).map(|(a, b)| a * b).sum())
        .collect();
    s.iter().sum()
}

impl System<'_> {
    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let m = self.m;
        let ni = m.neighbour.len();
        (0..self.diag.len())
            .into_par_iter()
            .with_min_len(PIECE)
            .map(|c| {
                let mut s = self.diag[c] * x[c];
                for &q in &m.cell_faces[m.cell_ptr[c] as usize..m.cell_ptr[c + 1] as usize] {
                    let f = face_index(q);
                    if f < ni {
                        let o = m.owner[f] as usize;
                        let n = if o == c { m.neighbour[f] as usize } else { o };
                        s -= self.k[f] * x[n];
                    }
                }
                s
            })
            .collect()
    }

    /// (D + L) x = r by conjugate gradients with the diagonal as
    /// preconditioner, until the preconditioned residual norm has fallen by
    /// the factor `tol`; returns x and the steps.
    fn conjugate_gradients(&self, d: &[f64], r0: &[f64], tol: f64) -> (Vec<f64>, u32) {
        let n = r0.len();
        let inv: Vec<f64> = (0..n)
            .map(|c| 1.0 / (d[c] + self.diag[c]).max(1e-300))
            .collect();
        let mut x = vec![0.0; n];
        let mut r = r0.to_vec();
        let mut z: Vec<f64> = r.iter().zip(&inv).map(|(a, b)| a * b).collect();
        let mut p = z.clone();
        let mut rz = inner(&r, &z);
        let stop = rz * tol.max(1e-8).powi(2);
        let mut its = 0;
        while its < MAX_CG && rz > stop && rz > 0.0 {
            its += 1;
            let mut ap = self.apply(&p);
            for c in 0..n {
                ap[c] += d[c] * p[c];
            }
            let a = rz / inner(&p, &ap);
            for c in 0..n {
                x[c] += a * p[c];
                r[c] -= a * ap[c];
                z[c] = r[c] * inv[c];
            }
            let new = inner(&r, &z);
            let b = new / rz;
            rz = new;
            for c in 0..n {
                p[c] = z[c] + b * p[c];
            }
        }
        (x, its)
    }
}

/// A velocity field linear in one cell with given normal components on its
/// faces: the mean by Gauss's theorem, the gradient of least norm that fits
/// the faces (on a brick the interpolation between opposite faces).
struct LinearField {
    x: [f64; 3],
    mean: [f64; 3],
    grad: [[f64; 3]; 3],
}

impl LinearField {
    /// `None` when nothing passes the faces of cell `c`.
    fn of(env: &Env, c: usize, speed: &[f64]) -> Option<Self> {
        let (m, geo) = (env.mesh, env.geo);
        let x = geo.cell_centroid[c];
        let faces = &m.cell_faces[m.cell_ptr[c] as usize..m.cell_ptr[c + 1] as usize];
        if faces.iter().all(|&k| speed[face_index(k)] == 0.0) {
            return None;
        }
        let side = |f: usize| if m.owner[f] as usize == c { 1.0 } else { -1.0 };
        let mut mean = [0.0; 3];
        for &k in faces {
            let f = face_index(k);
            let q = side(f) * speed[f] * dot(geo.face_area[f], geo.face_area[f]).sqrt();
            for (i, u) in mean.iter_mut().enumerate() {
                *u += q * (geo.face_centroid[f][i] - x[i]) / geo.cell_volume[c];
            }
        }
        // rows n_i r_k G_ik = u_f − n · mean, of least norm: G = Aᵀ y with
        // (A Aᵀ + δ) y = b
        let nf = faces.len();
        let mut a: Vec<[f64; 9]> = Vec::with_capacity(nf);
        let mut b: Vec<f64> = Vec::with_capacity(nf);
        for &k in faces {
            let f = face_index(k);
            let s = geo.face_area[f];
            let l = dot(s, s).sqrt();
            let n = s.map(|v| v / l);
            let mut row = [0.0; 9];
            for i in 0..3 {
                for j in 0..3 {
                    row[3 * i + j] = n[i] * (geo.face_centroid[f][j] - x[j]);
                }
            }
            a.push(row);
            b.push(speed[f] - dot(n, mean));
        }
        let mut g = vec![0.0; nf * nf];
        let mut largest = 0.0f64;
        for i in 0..nf {
            for j in 0..nf {
                g[i * nf + j] = a[i].iter().zip(&a[j]).map(|(x, y)| x * y).sum();
            }
            largest = largest.max(g[i * nf + i]);
        }
        for i in 0..nf {
            g[i * nf + i] += 1e-9 * largest;
        }
        // Cholesky
        for j in 0..nf {
            for i in j..nf {
                let mut s = g[i * nf + j];
                for k in 0..j {
                    s -= g[i * nf + k] * g[j * nf + k];
                }
                g[i * nf + j] = if i == j {
                    s.max(1e-12 * largest).sqrt()
                } else {
                    s / g[j * nf + j]
                };
            }
        }
        for i in 0..nf {
            let s: f64 = (0..i).map(|k| g[i * nf + k] * b[k]).sum();
            b[i] = (b[i] - s) / g[i * nf + i];
        }
        for i in (0..nf).rev() {
            let s: f64 = (i + 1..nf).map(|k| g[k * nf + i] * b[k]).sum();
            b[i] = (b[i] - s) / g[i * nf + i];
        }
        let mut grad = [[0.0; 3]; 3];
        for (row, y) in a.iter().zip(&b) {
            for i in 0..3 {
                for j in 0..3 {
                    grad[i][j] += y * row[3 * i + j];
                }
            }
        }
        Some(Self { x, mean, grad })
    }

    fn at(&self, x: [f64; 3]) -> [f64; 3] {
        let r = [x[0] - self.x[0], x[1] - self.x[1], x[2] - self.x[2]];
        std::array::from_fn(|i| self.mean[i] + dot(self.grad[i], r))
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The signed volume of a tetrahedron.
fn tet_volume(p: &[[f64; 3]; 4]) -> f64 {
    let d = |k: usize| -> [f64; 3] { std::array::from_fn(|i| p[k][i] - p[0][i]) };
    let (a, b, c) = (d(1), d(2), d(3));
    (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]))
        / 6.0
}

/// The face of a packed entry of `Mesh::cell_faces`.
fn face_index(k: u32) -> usize {
    foehncraft_kernels::unpack_face(k).0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_inverse_of_the_stress() {
        let l = Law {
            cp: 0.63,
            ps: 30.0,
            beta: 3.0,
        };
        for phi in [1e-3, 0.05, 0.3, 0.55, 0.62, 0.6299] {
            let (x, s) = l.inverse(l.tau(phi));
            assert!((x - phi).abs() < 1e-10, "{phi} {x}");
            assert!((s * bed::stress_slope(phi, 0.63, 30.0, 3.0) - 1.0).abs() < 1e-6);
        }
    }
}
