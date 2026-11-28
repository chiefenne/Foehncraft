//! Thermal radiation in the energy equation of a conjugate case (step 29,
//! R1b): the Monte Carlo transport of `foehncraft-radiation` on the gas
//! regions of the case, coupled to the temperature of the full mesh.
//!
//! `[radiation] regions` names the fluid regions whose gas radiates (`fluid`
//! for every fluid cell, or fluid regions of `[regions]`); they may be any
//! number and need not touch. Their cells form the *radiation mesh*:
//!
//! - the faces between two radiating cells stay inner faces, and the
//!   periodic pairs of the radiating cells stay periodic, so a bundle that
//!   leaves through a periodic face goes on from its partner (the walk
//!   wraps, R1b);
//! - every face between a radiating cell and another cell (a solid, or a
//!   fluid that does not radiate) is a grey diffuse wall at the face
//!   temperature, with the `emissivity` of the material on the other side;
//! - the boundaries of the mesh keep their kind: walls (also slip walls)
//!   are grey with `[radiation] emissivity.<boundary>` at the boundary
//!   temperature, symmetry and wedge planes are mirrors, inlets and outlets
//!   are open to cold surroundings.
//!
//! The gas absorbs with the `absorption_coefficient` κ of its material (0,
//! the default, is a transparent gas: radiation from wall to wall only).
//!
//! **Coupling.** Every `interval` energy solves (the first one included) a
//! radiation call takes the temperatures of the last solve. Its net powers
//! (absorbed − emitted, W) go into a running mean over the last `average`
//! calls (the window grows to half of the calls made, so the statistical
//! noise of the bundles falls as a steady run settles). The energy rows
//! take them as linearised sources S = Q − G (T − T*) (Fleck and Cummings,
//! J. Comput. Phys. 8 (1971) 313–342, the emission implicit):
//!
//! - in each radiating cell, Q the mean net power and G = 16 κ σ T*³ V;
//! - at each wall face between the gas and a solid, the net power the wall
//!   absorbs goes into the cell behind the face (the opaque surface belongs
//!   to it), with G = 4 ε σ T_f*³ A ∂T_f/∂T, the face temperature T_f
//!   interpolated with the conductances k/δ of the two cells;
//! - at a wall boundary of the mesh, into the gas cell when the wall's heat
//!   flow is not fixed by a temperature (adiabatic, a flux, a convection
//!   condition: the massless surface gives it to the gas); a wall at a
//!   fixed temperature takes it out of the domain.
//!
//! The ledger books the sum of the sources as `thermal radiation`: zero in
//! a closed enclosure up to the roulette of the bundles, minus what leaves
//! through open boundaries and fixed-temperature walls otherwise.
//!
//! Not in this version: a case without solid regions (the energy view of a
//! conjugate case carries the full mesh), ranks, scattering, non-grey gases
//! and walls.

use crate::case::FlowCase;
use crate::materials::RegionKind;
use anyhow::{Result, anyhow};
use foehncraft_mesh::builder::MeshBuilder;
use foehncraft_mesh::{Geometry, Mesh};
use foehncraft_radiation::{Domain, SIGMA, Settings, Wall};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The boundary of the radiation mesh between a radiating gas and the
/// cells that do not radiate.
pub const INTERFACE: &str = "radiation-interface";

/// `[radiation]`: thermal radiation of gas regions (R1b).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RadiationSection {
    /// The fluid regions whose gas radiates: `fluid` (every fluid cell) or
    /// fluid regions of `[regions]`.
    pub regions: Vec<String>,
    /// Energy bundles of a radiation call (about; every emitter gets its
    /// share of the power, at least one).
    pub bundles: u64,
    /// Energy solves (outer iterations; a transient step has several)
    /// between two radiation calls; the first solve makes one.
    pub interval: u32,
    /// Calls in the running mean of the net powers (at least; the window
    /// grows to half of the calls made).
    pub average: u32,
    /// Batches of the statistical error of a call (≥ 2).
    pub batches: u32,
    /// A steady run stops when, besides the residuals, the running mean of
    /// the net wall powers changed in the last call by less than this
    /// fraction of the largest one (and the window of `average` calls is
    /// full).
    pub tolerance: f64,
    /// A steady run stops only when the radiation balance of the running
    /// mean closes to this fraction of the largest wall group (absorbed
    /// minus emitted over walls and gas, plus what escapes); while it does
    /// not, the temperatures still move and the window stays at `average`
    /// calls.
    pub balance: f64,
    /// Emissivity of the walls (boundaries of the mesh of `type = "wall"`
    /// or `"slip-wall"`) that bound a radiating gas, by boundary.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub emissivity: BTreeMap<String, f64>,
}

impl Default for RadiationSection {
    fn default() -> Self {
        Self {
            regions: Vec::new(),
            bundles: 100_000,
            interval: 10,
            average: 10,
            batches: 8,
            tolerance: 1e-3,
            balance: 1e-2,
            emissivity: BTreeMap::new(),
        }
    }
}

/// What a radiation call and its running mean gave, for the run summary.
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationSummary {
    /// Radiation calls of the run.
    pub calls: u64,
    /// Bundles of the last call.
    pub bundles: i64,
    /// Cells of the radiation mesh.
    pub cells: usize,
    /// The net power the walls absorb, mean of the running window (W), by
    /// wall: `interface-<region>` for the faces to a region, the boundary
    /// name for a wall of the mesh.
    pub walls: Vec<RadiationWall>,
    /// The net power the gas absorbs (W, absorbed − emitted, mean).
    pub gas: f64,
    /// The power that leaves through open boundaries (W, last call).
    pub escaped: f64,
    /// The largest standard error of the last call's net power of a wall
    /// group, relative to the largest absolute net power of a group.
    pub relative_error: f64,
    /// Whether the energy account of every call closed to the quantum.
    pub ledger_closed: bool,
}

/// One wall group of [`RadiationSummary`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, schemars::JsonSchema)]
pub struct RadiationWall {
    /// `interface-<region>` or a boundary name.
    pub name: String,
    /// Net power absorbed (W, mean of the running window).
    pub net: f64,
    /// Area (m²).
    pub area: f64,
    /// Area-mean temperature of the last call (K).
    pub temperature: f64,
}

/// What a boundary face of the radiation mesh is.
#[derive(Debug, Clone, Copy)]
enum Role {
    /// A face between the gas cell `gas` and the cell `other` of the full
    /// mesh that does not radiate (full face `face`).
    Interface { gas: u32, other: u32, face: u32 },
    /// A wall of the full mesh: its boundary face (index from the first
    /// boundary face), whether its temperature is fixed.
    Wall { bface: u32, fixed: bool },
    /// A symmetry or wedge plane.
    Mirror,
    /// An inlet or outlet.
    Open,
}

/// One boundary face of the radiation mesh.
#[derive(Debug, Clone, Copy)]
struct Face {
    role: Role,
    /// Emissivity of a wall.
    eps: f64,
    /// Wall group (index of [`Coupling::groups`]).
    group: u32,
}

/// The radiation of a conjugate case.
#[derive(Debug)]
pub struct Coupling {
    section: RadiationSection,
    mesh: Mesh,
    geo: Geometry,
    /// Per cell of the radiation mesh: the cell of the full mesh.
    cell: Vec<u32>,
    /// Absorption coefficient per cell of the radiation mesh.
    kappa: Vec<f64>,
    /// Per boundary face of the radiation mesh.
    faces: Vec<Face>,
    /// Names of the wall groups.
    groups: Vec<String>,
    solves: u64,
    calls: u64,
    /// The relative change of the running mean of the wall groups in the
    /// last call.
    change: f64,
    /// The relative imbalance of the running mean in the last call.
    imbalance: f64,
    /// The call from which the window of the running mean grows (the last
    /// call whose mean did not balance).
    since: u64,
    /// Running mean of the escaped power (W).
    mean_escaped: f64,
    /// Running means of the net powers (W): per cell and per boundary face
    /// of the radiation mesh.
    mean_cell: Vec<f64>,
    mean_face: Vec<f64>,
    summary: RadiationSummary,
}

fn err(msg: String) -> anyhow::Error {
    crate::diag::err(
        crate::diag::Diagnostic::new(crate::diag::RAD_CONFIG, msg).key("radiation".to_string()),
    )
}

/// The material of an energy region (`fluid` the fluid's).
fn region_material(case: &FlowCase, region: &str) -> Option<String> {
    if region == "fluid" {
        return case.fluid.material.clone();
    }
    let r = case.regions.get(region)?;
    r.material.clone().or_else(|| {
        (r.kind == RegionKind::Fluid)
            .then(|| case.fluid.material.clone())
            .flatten()
    })
}

/// A key of the material of `region` (`None` when the region has no
/// material of its own or the material lacks the key).
fn material_key(
    case: &FlowCase,
    region: &str,
    key: impl Fn(&crate::materials::MaterialSection) -> Option<f64>,
) -> Result<Option<(String, Option<f64>)>> {
    let Some(name) = region_material(case, region) else {
        return Ok(None);
    };
    let m = crate::materials::lookup(&name, &case.materials)?;
    Ok(Some((name, key(&m))))
}

impl Coupling {
    /// The radiation of `case` (the full case of a conjugate case) on its
    /// full mesh: `mat_cell` and `regions` the materials of the energy
    /// equation per cell; `None` without `[radiation]`.
    pub fn build(
        case: &FlowCase,
        mesh: &Mesh,
        mat_cell: &[u32],
        regions: &[String],
    ) -> Result<Option<Self>> {
        let Some(sec) = case.radiation.clone() else {
            return Ok(None);
        };
        if sec.regions.is_empty() {
            return Err(err(
                "[radiation] regions is empty: name the fluid regions whose gas radiates \
                 (`fluid` for every fluid cell)"
                    .into(),
            ));
        }
        if sec.bundles == 0
            || sec.interval == 0
            || sec.average == 0
            || sec.batches < 2
            || !(sec.tolerance > 0.0 && sec.tolerance < 1.0)
            || !(sec.balance > 0.0 && sec.balance < 1.0)
        {
            return Err(err(format!(
                "[radiation] needs bundles ≥ 1, interval ≥ 1, average ≥ 1, batches ≥ 2 and \
                 0 < tolerance, balance < 1 (given {}, {}, {}, {}, {}, {})",
                sec.bundles, sec.interval, sec.average, sec.batches, sec.tolerance, sec.balance
            )));
        }
        for (b, &e) in &sec.emissivity {
            if !(e > 0.0 && e <= 1.0) {
                return Err(err(format!(
                    "[radiation] emissivity.{b} = {e}: an emissivity is in (0, 1]"
                )));
            }
            if mesh.boundary(b).is_none() {
                return Err(err(format!(
                    "[radiation] emissivity.{b}: the mesh has no boundary `{b}`"
                )));
            }
        }
        // the radiating cells
        let nc = mesh.n_cells;
        let mut gas = vec![false; nc];
        for r in &sec.regions {
            let fluid_region = r == "fluid"
                || case
                    .regions
                    .get(r)
                    .is_some_and(|x| x.kind == RegionKind::Fluid);
            if !fluid_region {
                return Err(err(format!(
                    "[radiation] regions: `{r}` is not a fluid region (`fluid` or a \
                     [regions.<name>] of kind \"fluid\"); a solid does not radiate inside"
                )));
            }
            let cells = crate::cht::region_cells(case, mesh, mat_cell, regions, r)
                .ok_or_else(|| err(format!("[radiation] regions: unknown region `{r}`")))?;
            for c in cells {
                gas[c as usize] = true;
            }
        }
        // κ per material, ε per material (read where needed)
        let mut kappa_mat = vec![0.0; regions.len()];
        let mut eps_mat: Vec<Option<f64>> = vec![None; regions.len()];
        for (i, r) in regions.iter().enumerate() {
            if let Some((name, k)) = material_key(case, r, |m| m.absorption_coefficient)? {
                let k = k.unwrap_or(0.0);
                if !(k >= 0.0 && k.is_finite()) {
                    return Err(err(format!(
                        "material `{name}`: absorption_coefficient = {k}; it is ≥ 0 (1/m)"
                    )));
                }
                kappa_mat[i] = k;
            }
            if let Some((name, e)) = material_key(case, r, |m| m.emissivity)? {
                if let Some(e) = e
                    && !(e > 0.0 && e <= 1.0)
                {
                    return Err(err(format!(
                        "material `{name}`: emissivity = {e}; an emissivity is in (0, 1]"
                    )));
                }
                eps_mat[i] = e;
            }
        }
        let eps_of = |c: usize| -> Result<f64> {
            let m = mat_cell[c] as usize;
            eps_mat[m].ok_or_else(|| {
                let mat = region_material(case, &regions[m])
                    .map_or_else(|| "(none)".to_string(), |n| format!("`{n}`"));
                err(format!(
                    "region `{}` (material {mat}) faces a radiating gas: its material needs an \
                     `emissivity` (0 < ε ≤ 1) in [materials.<name>]",
                    regions[m]
                ))
            })
        };

        // the radiation mesh: nodes of the gas cells in the order of the full mesh
        let mut local = vec![u32::MAX; nc];
        let mut cell = Vec::new();
        for c in 0..nc {
            if gas[c] {
                local[c] = cell.len() as u32;
                cell.push(c as u32);
            }
        }
        if cell.is_empty() {
            return Err(err("[radiation] regions hold no cell".into()));
        }
        let mut node = vec![u32::MAX; mesh.n_points()];
        let mut used = Vec::new();
        for &c in &cell {
            for (f, _) in mesh.cell_face_iter(c as usize) {
                for &v in mesh.face(f) {
                    if node[v as usize] == u32::MAX {
                        node[v as usize] = 0;
                        used.push(v);
                    }
                }
            }
        }
        used.sort_unstable();
        for (i, &v) in used.iter().enumerate() {
            node[v as usize] = i as u32;
        }
        let points: Vec<[f64; 3]> = used.iter().map(|&v| mesh.points[v as usize]).collect();
        let mut b = MeshBuilder::new(points, cell.len());
        b.allow_shared_pairs();
        b.set_zones(
            mesh.zones.clone(),
            cell.iter().map(|&c| mesh.cell_zone[c as usize]).collect(),
        );
        for p in &mesh.boundaries {
            if p.range().any(|f| gas[mesh.owner[f] as usize]) {
                b.declare_boundary(&p.name);
            }
        }
        let ni = mesh.n_interior_faces();
        let per_start = mesh.periodic_start();
        let remap = |nodes: &[u32], rev: bool| -> Vec<u32> {
            let mut v: Vec<u32> = nodes.iter().map(|&n| node[n as usize]).collect();
            if rev {
                v[1..].reverse();
            }
            v
        };
        let mut pairs: Vec<usize> = Vec::new();
        // (insertion order) the role of each boundary face, None: inner
        let mut inserted: Vec<Option<(Role, u32)>> = Vec::new();
        let mut groups: Vec<String> = Vec::new();
        let mut group = |name: String| -> u32 {
            match groups.iter().position(|g| *g == name) {
                Some(i) => i as u32,
                None => {
                    groups.push(name);
                    (groups.len() - 1) as u32
                }
            }
        };
        let mut eps_face: Vec<f64> = Vec::new();
        for f in 0..mesh.n_faces() {
            let o = mesh.owner[f] as usize;
            if f >= per_start && f < ni {
                let n = mesh.neighbour[f] as usize;
                if !gas[o] {
                    continue;
                }
                let per = mesh.periodic.as_ref().expect("periodic faces");
                let k = per.pair[f - per_start] as usize;
                let pr = &per.pairs[k];
                if !gas[n] {
                    return Err(err(format!(
                        "periodic pair `{}`–`{}`: a radiating cell meets a cell that does not \
                         radiate across the pair (face at {:?}); the regions must repeat",
                        pr.a,
                        pr.b,
                        crate::fluids::face_centroid(mesh, f)
                    )));
                }
                if !pairs.contains(&k) {
                    pairs.push(k);
                    b.declare_boundary(&pr.a);
                    b.declare_boundary(&pr.b);
                }
                let name = if pr.a_faces.contains(&f) {
                    &pr.a
                } else {
                    &pr.b
                };
                b.add_boundary(&remap(mesh.face(f), false), local[o], name);
                // paired again below: an inner face of the radiation mesh
                inserted.push(None);
                eps_face.push(0.0);
            } else if f < ni {
                let n = mesh.neighbour[f] as usize;
                match (gas[o], gas[n]) {
                    (true, true) => {
                        b.add_interior(&remap(mesh.face(f), false), local[o], local[n]);
                        inserted.push(None);
                        eps_face.push(0.0);
                    }
                    (true, false) | (false, true) => {
                        let (g, other) = if gas[o] { (o, n) } else { (n, o) };
                        b.add_boundary(&remap(mesh.face(f), !gas[o]), local[g], INTERFACE);
                        // the name the energy summary gives these faces
                        let (rg, ro) = (
                            &regions[mat_cell[g] as usize],
                            &regions[mat_cell[other] as usize],
                        );
                        let gr = group(if rg == "fluid" {
                            crate::cht::interface_name(ro)
                        } else {
                            crate::cht::interface_name(&format!("{rg}-{ro}"))
                        });
                        inserted.push(Some((
                            Role::Interface {
                                gas: g as u32,
                                other: other as u32,
                                face: f as u32,
                            },
                            gr,
                        )));
                        eps_face.push(eps_of(other)?);
                    }
                    (false, false) => {}
                }
            } else if gas[o] {
                let p = mesh.boundary_of(f).expect("a boundary face");
                let name = &mesh.boundaries[p].name;
                b.add_boundary(&remap(mesh.face(f), false), local[o], name);
                use crate::bc::BoundaryCondition as Bc;
                let (role, eps) = match case.boundary.get(name) {
                    Some(Bc::Wall { .. } | Bc::SlipWall) => {
                        let e = *sec.emissivity.get(name).ok_or_else(|| {
                            err(format!(
                                "wall `{name}` bounds a radiating gas: give its emissivity \
                                 [radiation] emissivity.{name} (0 < ε ≤ 1)"
                            ))
                        })?;
                        let fixed = case
                            .boundary_energy
                            .get(name)
                            .is_some_and(|t| t.temperature.is_some());
                        (
                            Role::Wall {
                                bface: (f - ni) as u32,
                                fixed,
                            },
                            e,
                        )
                    }
                    Some(Bc::Symmetry | Bc::Wedge) => (Role::Mirror, 0.0),
                    Some(Bc::Periodic { .. }) => {
                        return Err(err(format!(
                            "boundary `{name}`: an unpaired periodic boundary bounds a \
                             radiating gas"
                        )));
                    }
                    _ => (Role::Open, 0.0),
                };
                let gr = group(name.clone());
                inserted.push(Some((role, gr)));
                eps_face.push(eps);
            }
        }
        let (sub, order) = b
            .finish_with_order()
            .map_err(|e| anyhow!("radiation mesh: {e}"))?;
        let mut role: Vec<Option<(Role, u32)>> =
            order.iter().map(|&i| inserted[i as usize]).collect();
        let mut eps: Vec<f64> = order.iter().map(|&i| eps_face[i as usize]).collect();
        let sub = match &mesh.periodic {
            Some(per) if !pairs.is_empty() => {
                pairs.sort_unstable();
                let specs: Vec<foehncraft_mesh::periodic::PairSpec> = pairs
                    .iter()
                    .map(|&k| foehncraft_mesh::periodic::PairSpec {
                        a: per.pairs[k].a.clone(),
                        b: per.pairs[k].b.clone(),
                        translation: Some(per.pairs[k].translation),
                    })
                    .collect();
                let (m, ord) = foehncraft_mesh::periodic::pair_with_order(&sub, &specs)
                    .map_err(|e| anyhow!("radiation mesh: {e}"))?;
                role = ord.iter().map(|&i| role[i]).collect();
                eps = ord.iter().map(|&i| eps[i]).collect();
                m
            }
            _ => sub,
        };
        let sni = sub.n_interior_faces();
        let mut faces = Vec::with_capacity(sub.n_faces() - sni);
        for f in sni..sub.n_faces() {
            let (r, g) = role[f].ok_or_else(|| anyhow!("radiation mesh: face {f} has no role"))?;
            faces.push(Face {
                role: r,
                eps: eps[f],
                group: g,
            });
        }
        let geo = Geometry::compute(&sub);
        let kappa = cell
            .iter()
            .map(|&c| kappa_mat[mat_cell[c as usize] as usize])
            .collect();
        let n_cells = sub.n_cells;
        let nb = faces.len();
        Ok(Some(Self {
            section: sec,
            mesh: sub,
            geo,
            cell,
            kappa,
            faces,
            groups,
            solves: 0,
            calls: 0,
            change: f64::INFINITY,
            imbalance: f64::INFINITY,
            since: 0,
            mean_escaped: 0.0,
            mean_cell: vec![0.0; n_cells],
            mean_face: vec![0.0; nb],
            summary: RadiationSummary::default(),
        }))
    }

    /// Whether a steady run may stop: the window of the running mean is
    /// full and the last call changed the mean net power of the wall groups
    /// by less than `tolerance` of the largest. Between calls the energy
    /// converges to the sources of the last call, so the residuals alone do
    /// not tell whether the radiation has settled.
    pub fn settled(&self) -> bool {
        self.calls >= self.since + u64::from(self.section.average).max(2)
            && self.change < self.section.tolerance
            && self.imbalance < self.section.balance
    }

    /// The summary of the last call.
    pub fn summary(&self) -> &RadiationSummary {
        &self.summary
    }

    /// Before an energy solve of the energy view `fe` (on the full mesh
    /// `mesh`, `geo`): every `interval` solves a radiation call, and the
    /// linearised sources of the running mean into the energy rows.
    pub(crate) fn update(
        &mut self,
        fe: &mut crate::simplec::Flow,
        mesh: &Mesh,
        geo: &Geometry,
    ) -> Result<()> {
        let k = self.solves;
        self.solves += 1;
        if !k.is_multiple_of(u64::from(self.section.interval)) {
            return Ok(());
        }
        let Some(sc) = fe.scalars.as_mut() else {
            return Ok(());
        };
        let dev = fe.dev.as_mut();
        let Some(t) = sc.temperature(dev)? else {
            return Ok(());
        };
        let tb = sc.energy_boundary_temperature(dev)?.unwrap_or_default();
        let (_, _, cond) = sc
            .energy_cell_materials(&t)
            .ok_or_else(|| anyhow!("radiation without the energy equation"))?;
        let ni = mesh.n_interior_faces();
        // the face temperature of an interface from the two cells, and its
        // slope in the temperature of the cell behind the face
        let face_t = |gas: usize, other: usize, f: usize| -> (f64, f64) {
            let (n, _) = geo.normal_area(f);
            let xf = geo.face_centroid[f];
            let dist = |c: usize| -> f64 {
                let x = geo.cell_centroid[c];
                ((xf[0] - x[0]) * n[0] + (xf[1] - x[1]) * n[1] + (xf[2] - x[2]) * n[2])
                    .abs()
                    .max(1e-300)
            };
            let cg = cond[gas] / dist(gas);
            let co = cond[other] / dist(other);
            let w = co / (cg + co);
            ((1.0 - w) * t[gas] + w * t[other], w)
        };
        let t_sub: Vec<f64> = self.cell.iter().map(|&c| t[c as usize]).collect();
        let mut walls = Vec::with_capacity(self.faces.len());
        let mut tf = Vec::with_capacity(self.faces.len());
        for fc in &self.faces {
            let (w, tw) = match fc.role {
                Role::Interface { gas, other, face } => {
                    let (x, _) = face_t(gas as usize, other as usize, face as usize);
                    (Wall::grey(fc.eps, x), x)
                }
                Role::Wall { bface, .. } => {
                    let x = tb
                        .get(bface as usize)
                        .copied()
                        .unwrap_or_else(|| t[mesh.owner[ni + bface as usize] as usize]);
                    (Wall::grey(fc.eps, x), x)
                }
                Role::Mirror => (Wall::mirror(), 0.0),
                Role::Open => (Wall::open(), 0.0),
            };
            walls.push(w);
            tf.push(tw);
        }
        let s = Settings {
            bundles: self.section.bundles,
            batches: self.section.batches,
            call: self.calls,
            ..Settings::default()
        };
        let sol =
            Domain::whole(&self.mesh, &self.geo).solve_faces(&t_sub, &self.kappa, &walls, &s)?;
        self.calls += 1;
        // the window of the running mean: `average` calls, growing with
        // the run to half of its calls, so the noise falls as the run
        // settles while the early calls (far from the final temperatures)
        // drop out
        let window = u64::from(self.section.average).max((self.calls - self.since) / 2);
        let wgt = 1.0 / (self.calls.min(window) as f64);
        let sfirst = self.mesh.n_interior_faces();
        // only the absorbed powers are averaged: the emission is known
        // exactly from the temperatures of each solve, so the mean does not
        // lag behind the temperatures while they still move
        for (c, m) in self.mean_cell.iter_mut().enumerate() {
            let p = sol.absorbed[c] as f64 * sol.quantum;
            *m += wgt * (p - *m);
        }
        let area = |f: usize| -> f64 {
            let a = self.geo.face_area[sfirst + f];
            (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
        };
        self.mean_escaped += wgt * (sol.ledger.escaped as f64 * sol.quantum - self.mean_escaped);
        for (f, m) in self.mean_face.iter_mut().enumerate() {
            let p = sol.wall_absorbed[f] as f64 * sol.quantum;
            *m += wgt * (p - *m);
        }
        let t4 = |x: f64| x * x * x * x;
        // the net powers of the mean: absorbed minus the exact emission
        let net_cell: Vec<f64> = (0..self.cell.len())
            .map(|c| {
                self.mean_cell[c]
                    - 4.0 * self.kappa[c] * SIGMA * t4(t_sub[c]) * self.geo.cell_volume[c]
            })
            .collect();
        let net_face: Vec<f64> = self
            .faces
            .iter()
            .enumerate()
            .map(|(f, fc)| match fc.role {
                Role::Interface { .. } | Role::Wall { .. } => {
                    self.mean_face[f] - fc.eps * SIGMA * t4(tf[f]) * area(f)
                }
                Role::Mirror | Role::Open => 0.0,
            })
            .collect();
        // the rows S = Q − G (T − T*) as (cell, Q + G T*, G) and Q
        let t3 = |x: f64| x * x * x;
        let mut rows: Vec<(u32, f64, f64)> = Vec::new();
        let mut qs: Vec<f64> = Vec::new();
        for (c, &full) in self.cell.iter().enumerate() {
            let tc = t_sub[c];
            let g = 16.0 * self.kappa[c] * SIGMA * t3(tc) * self.geo.cell_volume[c];
            let q = net_cell[c];
            if q != 0.0 || g != 0.0 {
                rows.push((full, q + g * tc, g));
                qs.push(q);
            }
        }
        for (f, fc) in self.faces.iter().enumerate() {
            let q = net_face[f];
            let (cell, g, tc) = match fc.role {
                Role::Interface { gas, other, face } => {
                    let (x, w) = face_t(gas as usize, other as usize, face as usize);
                    let g = 4.0 * fc.eps * SIGMA * t3(x) * area(f) * w;
                    (other, g, t[other as usize])
                }
                Role::Wall { fixed: false, .. } => {
                    let gas = self.cell[self.mesh.owner[sfirst + f] as usize];
                    (gas, 0.0, t[gas as usize])
                }
                _ => continue,
            };
            rows.push((cell, q + g * tc, g));
            qs.push(q);
        }
        sc.set_energy_radiation(dev, Some((rows, qs)))?;

        // the summary
        let ng = self.groups.len();
        let (mut net, mut ar, mut tm) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
        let mut err2 = vec![0.0; ng];
        for (f, fc) in self.faces.iter().enumerate() {
            if matches!(fc.role, Role::Mirror) {
                continue;
            }
            let g = fc.group as usize;
            let a = area(f);
            net[g] += net_face[f];
            ar[g] += a;
            tm[g] += tf[f] * a;
            err2[g] += (sol.wall_net_error[f] * a).powi(2);
        }
        let largest = net.iter().fold(0.0f64, |m, &x| m.max(x.abs()));
        let old: Vec<f64> = self.summary.walls.iter().map(|w| w.net).collect();
        let new: Vec<f64> = (0..ng).filter(|&g| ar[g] > 0.0).map(|g| net[g]).collect();
        self.change = if old.len() == new.len() && largest > 0.0 {
            old.iter()
                .zip(&new)
                .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()))
                / largest
        } else if largest > 0.0 {
            f64::INFINITY
        } else {
            0.0
        };
        let gas: f64 = net_cell.iter().sum();
        self.imbalance = if largest > 0.0 {
            (net.iter().sum::<f64>() + gas + self.mean_escaped).abs() / largest
        } else {
            0.0
        };
        if self.imbalance >= self.section.balance {
            self.since = self.calls;
        }
        let rel = if largest > 0.0 {
            err2.iter().fold(0.0f64, |m, &x| m.max(x.sqrt())) / largest
        } else {
            0.0
        };
        let closed = sol.ledger.closes() && (self.calls == 1 || self.summary.ledger_closed);
        self.summary = RadiationSummary {
            calls: self.calls,
            bundles: sol.bundles,
            cells: self.cell.len(),
            walls: (0..ng)
                .filter(|&g| ar[g] > 0.0)
                .map(|g| RadiationWall {
                    name: self.groups[g].clone(),
                    net: net[g],
                    area: ar[g],
                    temperature: tm[g] / ar[g],
                })
                .collect(),
            gas,
            escaped: sol.ledger.escaped as f64 * sol.quantum,
            relative_error: rel,
            ledger_closed: closed,
        };
        Ok(())
    }
}
