//! Conjugate heat transfer (stage 7, PR 7d1; D112, D157): solid regions in
//! the energy equation.
//!
//! One mesh holds the fluid and the solid regions. The flow is solved on
//! the *fluid view*: the cells of the fluid, with every face between a
//! fluid and a solid cell turned into a no-slip wall boundary named
//! `interface-<solid region>`. The energy equation is solved on the *full
//! mesh*, all regions in one matrix: the mass flux of the fluid view is
//! copied onto the faces of the full mesh (zero in the solids), and the
//! faces between two materials take the series conductance
//!
//!   k_f = (δ_P + δ_N) / (δ_P/k_P + δ_N/k_N),
//!
//! with δ the normal distances of the two cell centroids to the face
//! (Patankar 1980, §4.2), so the heat flux is the same number on both sides
//! of the interface at every iteration (D117 (1)). The temperature-
//! dependent viscosity of the fluid goes back to the fluid view after each
//! energy solve.
//!
//! A **thin wall between two fluids** (`[interfaces.<name>] thin_wall`
//! between two fluid regions, D194 stage MF-D) has no cells: every face
//! between the two regions becomes a no-slip wall of each fluid in the
//! fluid view (`interface-<name>-<region>`), and carries R″ = t/k in series
//! with the two fluid sides in the energy equation.
//!
//! Case file: a `[regions.<name>]` table with `kind = "solid"`, the cell
//! zones and a material with density, specific heat and conductivity
//! (MAT006); the outer boundaries of a solid take the thermal conditions
//! of `[boundary.<name>.energy]` like any wall.

use crate::case::FlowCase;
use crate::materials::RegionKind;
use anyhow::{Result, anyhow};
use foehncraft_mesh::builder::MeshBuilder;
use foehncraft_mesh::{Geometry, Mesh};
use std::collections::BTreeMap;
use std::sync::Arc;

/// The prefix of the boundaries of the fluid view between the fluid and a
/// solid region.
pub const INTERFACE: &str = "interface-";

/// True for a case with the energy equation and at least one solid region
/// or a thin wall between two fluids: the energy equation then runs on a
/// mesh of its own ([`view`]).
pub fn is_cht(case: &FlowCase) -> bool {
    has_solids(case) || (case.energy.is_some() && crate::fluids::thin_walls(case).next().is_some())
}

/// True for a case with the energy equation and at least one solid region.
pub fn has_solids(case: &FlowCase) -> bool {
    case.energy.is_some() && case.regions.values().any(|r| r.kind == RegionKind::Solid)
}

/// The full mesh behind a fluid view, and the maps between the two.
#[derive(Debug)]
pub struct FluidView {
    /// The case as written (all regions, all boundaries).
    pub full_case: FlowCase,
    /// The full mesh and its geometry.
    pub mesh: Mesh,
    /// See `mesh`.
    pub geo: Geometry,
    /// Per cell of the fluid view: the cell of the full mesh.
    pub cell: Vec<u32>,
    /// Per face of the fluid view: the face of the full mesh.
    pub face: Vec<u32>,
    /// Per face of the fluid view: true where its normal is the opposite
    /// of that of the full face (interface faces whose fluid cell is the
    /// neighbour in the full mesh).
    pub flip: Vec<bool>,
    /// The solid region of each cell of the full mesh (`None`: fluid).
    pub solid: Vec<Option<String>>,
    /// The interface boundaries of the fluid view, by solid region.
    pub interfaces: Vec<String>,
    /// The faces of the full mesh that are thin walls between two fluids:
    /// two walls of the fluid view each, `interface-<entry>-<region>`.
    pub thin_faces: Vec<u32>,
    /// The faces of the full mesh that are phase-change interfaces: two
    /// walls of the fluid view each ([`crate::phase`]).
    pub phase_faces: Vec<u32>,
}

/// The name of the interface boundary of a solid region.
pub fn interface_name(region: &str) -> String {
    format!("{INTERFACE}{region}")
}

/// The solid region of every cell (by its cell zone).
fn solid_cells(case: &FlowCase, mesh: &Mesh) -> Vec<Option<String>> {
    let mut by_zone: BTreeMap<&str, &str> = BTreeMap::new();
    for (name, r) in &case.regions {
        if r.kind == RegionKind::Solid {
            for z in &r.zones {
                by_zone.insert(z.as_str(), name.as_str());
            }
        }
    }
    let zone_region: Vec<Option<String>> = mesh
        .zones
        .iter()
        .map(|z| by_zone.get(z.as_str()).map(|r| r.to_string()))
        .collect();
    (0..mesh.n_cells)
        .map(|c| zone_region[mesh.cell_zone[c] as usize].clone())
        .collect()
}

/// The cells of region `name` of the energy equation: `fluid` (every
/// fluid cell), a solid region (`mat_cell` indexes `regions`, the fluid
/// first) or a fluid region of `[regions]` (its zones); `None` for a name
/// the case does not have.
pub(crate) fn region_cells(
    case: &FlowCase,
    mesh: &Mesh,
    mat_cell: &[u32],
    regions: &[String],
    name: &str,
) -> Option<Vec<u32>> {
    let m = member(case, mesh, mat_cell, regions, name)?;
    Some(
        (0..mat_cell.len() as u32)
            .filter(|&c| m(c as usize))
            .collect(),
    )
}

/// Whether a cell is in region `name` (see [`region_cells`]), and whether
/// the region is a fluid.
#[allow(clippy::type_complexity)]
fn member<'a>(
    case: &'a FlowCase,
    mesh: &'a Mesh,
    mat_cell: &'a [u32],
    regions: &'a [String],
    name: &str,
) -> Option<Box<dyn Fn(usize) -> bool + 'a>> {
    // `fluid`: every fluid cell (D194: the fluid regions with a fluid of
    // their own included; they come after `fluid` and before the solids)
    let n_fluid = 1 + regions
        .iter()
        .skip(1)
        .take_while(|r| {
            case.regions
                .get(*r)
                .is_some_and(|x| x.kind == RegionKind::Fluid)
        })
        .count() as u32;
    if name == "fluid" {
        return Some(Box::new(move |c| mat_cell[c] < n_fluid));
    }
    if let Some(i) = regions.iter().skip(1).position(|r| r == name) {
        let i = (i + 1) as u32;
        return Some(Box::new(move |c| mat_cell[c] == i));
    }
    let r = case.regions.get(name)?;
    if r.kind != RegionKind::Fluid {
        return None;
    }
    let zones: Vec<bool> = mesh.zones.iter().map(|z| r.zones.contains(z)).collect();
    Some(Box::new(move |c| {
        mat_cell[c] < n_fluid && zones[mesh.cell_zone[c] as usize]
    }))
}

/// The `[interfaces]` entries of a conjugate case (stage 7d2): their
/// resistances and, per interior face of the full mesh on one of them, the
/// entry; CHT004 for an entry that is not on a region interface.
#[allow(clippy::type_complexity)]
pub(crate) fn interface_specs(
    case: &FlowCase,
    env: &crate::expr::Env,
    mesh: &Mesh,
    mat_cell: &[u32],
    regions: &[String],
) -> Result<(
    Vec<crate::conduction::Resistance>,
    std::collections::HashMap<u32, usize>,
)> {
    use crate::conduction::Resistance;
    use crate::diag::{self, Diagnostic};
    let bad = |name: &str, msg: String| {
        diag::err(Diagnostic::new(diag::CHT_INTERFACE, msg).key(format!("interfaces.{name}")))
    };
    let ni = mesh.n_interior_faces();
    let mut res = Vec::new();
    let mut of_face = std::collections::HashMap::new();
    let is_fluid = |n: &str| {
        n == "fluid"
            || case
                .regions
                .get(n)
                .is_some_and(|r| r.kind == RegionKind::Fluid)
    };
    for (name, sec) in &case.interfaces {
        let [a, b] = &sec.regions;
        let known: Vec<&str> = std::iter::once("fluid")
            .chain(case.regions.keys().map(|k| k.as_str()))
            .collect();
        let ma = member(case, mesh, mat_cell, regions, a);
        let mb = member(case, mesh, mat_cell, regions, b);
        let (Some(ma), Some(mb)) = (ma, mb) else {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}] regions = [\"{a}\", \"{b}\"]: a region the case does not \
                     have; the regions are {}",
                    known.join(", ")
                ),
            ));
        };
        if sec.phase_change.is_some() {
            // a phase-change interface ([`crate::phase`]): the faces conduct
            // nothing directly, each side conducts to the saturation
            // temperature of the interface
            let idx = res.len();
            res.push(Resistance::Fixed(1.0e30));
            for f in 0..ni {
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                if (ma(o) && mb(n)) || (mb(o) && ma(n)) {
                    of_face.insert(f as u32, idx);
                }
            }
            continue;
        }
        let between = crate::fluids::thin_walls(case).any(|(n, _)| n == name);
        if a == b || (is_fluid(a) && is_fluid(b) && !between) {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}] regions = [\"{a}\", \"{b}\"]: an interface is between two \
                     different regions; between two fluids it is a thin_wall, and both sides are \
                     fluid regions of [regions] (give the rest of the [fluid] a region too)"
                ),
            ));
        }
        let melts = |n: &str| {
            let m = match case.regions.get(n) {
                Some(r) if r.kind == RegionKind::Fluid => {
                    r.material.as_ref().or(case.fluid.material.as_ref())
                }
                Some(r) => r.material.as_ref(),
                None => case.fluid.material.as_ref(),
            };
            m.and_then(|m| crate::materials::lookup(m, &case.materials).ok())
                .is_some_and(|m| m.melting.is_some())
        };
        let gap = match &sec.casting_gap {
            Some(g) => {
                let one = usize::from(sec.contact_resistance.is_some())
                    + usize::from(sec.thin_wall.is_some());
                let wrong = if one > 0 {
                    Some("goes without contact_resistance and thin_wall".to_string())
                } else if melts(a) == melts(b) {
                    Some("needs one side with a material that melts, the metal".to_string())
                } else {
                    g.mistake()
                };
                if let Some(w) = wrong {
                    return Err(bad(name, format!("[interfaces.{name}] casting_gap {w}")));
                }
                Some(Resistance::Gap(g.clone()))
            }
            None => None,
        };
        let r = match (gap, &sec.contact_resistance, &sec.thin_wall) {
            (Some(g), _, _) => g,
            (None, Some(r), None) => {
                if !(r.is_finite() && *r >= 0.0) {
                    return Err(bad(
                        name,
                        format!("[interfaces.{name}] contact_resistance must be ≥ 0 m²K/W, is {r}"),
                    ));
                }
                Resistance::Fixed(*r)
            }
            (None, None, Some(w)) => {
                if !(w.thickness.is_finite() && w.thickness > 0.0) {
                    return Err(bad(
                        name,
                        format!(
                            "[interfaces.{name}] thin_wall thickness must be > 0 m, is {}",
                            w.thickness
                        ),
                    ));
                }
                match (&w.conductivity, &w.material) {
                    (Some(k), None) if k.is_finite() && *k > 0.0 => {
                        Resistance::Fixed(w.thickness / k)
                    }
                    (None, Some(m)) => {
                        let sec_m = crate::materials::lookup(m, &case.materials)?;
                        let owner = format!("materials.{m}");
                        let Some(crate::materials::Conductivity::Isotropic(p)) =
                            &sec_m.conductivity
                        else {
                            return Err(bad(
                                name,
                                format!(
                                    "[interfaces.{name}] thin_wall material `{m}` needs one \
                                     conductivity (an isotropic k)"
                                ),
                            ));
                        };
                        let k = crate::materials::curve(
                            p,
                            "conductivity",
                            &owner,
                            &sec_m,
                            env,
                            case.fluid.conditions(),
                        )?;
                        Resistance::Wall(w.thickness, k)
                    }
                    _ => {
                        return Err(bad(
                            name,
                            format!(
                                "[interfaces.{name}] thin_wall needs one of `conductivity` (> 0 \
                                 W/(m K)) and `material`"
                            ),
                        ));
                    }
                }
            }
            _ => {
                return Err(bad(
                    name,
                    format!(
                        "[interfaces.{name}] needs one of `contact_resistance` (m²K/W), \
                         `thin_wall` and `casting_gap`"
                    ),
                ));
            }
        };
        let idx = res.len();
        res.push(r);
        let mut count = 0usize;
        for f in 0..ni {
            let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
            if (ma(o) && mb(n)) || (mb(o) && ma(n)) {
                if let Some(other) = of_face.insert(f as u32, idx) {
                    let other = case
                        .interfaces
                        .keys()
                        .nth(other)
                        .cloned()
                        .unwrap_or_default();
                    return Err(bad(
                        name,
                        format!(
                            "[interfaces.{name}] and [interfaces.{other}] share faces: one entry \
                             per pair of regions"
                        ),
                    ));
                }
                count += 1;
            }
        }
        if count == 0 {
            return Err(bad(
                name,
                format!(
                    "[interfaces.{name}]: regions `{a}` and `{b}` do not touch (no face between \
                     them)"
                ),
            ));
        }
    }
    Ok((res, of_face))
}

/// The fluid view of a case on its full mesh: the case of the flow (the
/// boundaries of the fluid cells and the interface walls, with the view
/// attached), its mesh and geometry. A case without solid regions and thin
/// walls between fluids comes back as it is.
pub fn view(case: &FlowCase, mesh: Mesh, geo: Geometry) -> Result<(FlowCase, Mesh, Geometry)> {
    let full_case = match &case.fluid_view {
        Some(v) => v.full_case.clone(),
        None => case.clone(),
    };
    if !is_cht(&full_case) {
        crate::need!(
            full_case.interfaces.is_empty(),
            CHT_INTERFACE,
            "[interfaces] needs the energy equation ([energy]) and a solid region \
             ([regions.<name>] kind = \"solid\") or a thin_wall between two fluid regions"
        );
        // a single-fluid case radiates on the flow's own mesh (BFB-3a, D460):
        // its walls with their thermal condition, no solid region needed
        crate::need!(
            full_case.radiation.is_none() || full_case.energy.is_some(),
            RAD_CONFIG,
            "[radiation] needs the energy equation ([energy])"
        );
        if full_case.radiation.is_some() {
            let moving = [
                (
                    !full_case.sliding.is_empty(),
                    "a sliding mesh ([[sliding]])",
                ),
                (
                    full_case.mesh_motion.is_some(),
                    "a moving mesh ([mesh_motion])",
                ),
                (full_case.engine.is_some(), "an engine mesh ([engine])"),
                (
                    !full_case.vof.phase.is_empty(),
                    "two phases with an interface ([vof])",
                ),
                (
                    !full_case.two_fluid.is_empty(),
                    "dispersed phases ([two_fluid])",
                ),
            ];
            for (on, what) in moving {
                crate::need!(
                    !on,
                    RAD_CONFIG,
                    "[radiation] with {what} is not in this version: the radiation mesh is \
                     built once on the fixed cells of one gas"
                );
            }
        }
        return Ok((full_case, mesh, geo));
    }
    for (name, r) in &full_case.regions {
        for z in &r.zones {
            crate::need!(
                mesh.zones.contains(z),
                REG_ZONE,
                "[regions.{name}] zone `{z}` is not a cell zone of the mesh; the mesh has {}",
                mesh.zones
                    .iter()
                    .map(|z| format!("`{z}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
    }
    // a region of zones without cells is a mesh that lost its zones (or a
    // zone box that misses the domain), not an empty region to ignore
    let mut count = vec![0usize; mesh.zones.len()];
    for &z in &mesh.cell_zone {
        if let Some(n) = count.get_mut(z as usize) {
            *n += 1;
        }
    }
    for (name, r) in &full_case.regions {
        let n: usize = r
            .zones
            .iter()
            .filter_map(|z| mesh.zones.iter().position(|y| y == z))
            .map(|k| count[k])
            .sum();
        crate::need!(
            n > 0,
            REG_ZONE,
            "[regions.{name}] has no cells: its zones {} hold no cell of the mesh",
            r.zones
                .iter()
                .map(|z| format!("`{z}`"))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }
    let solid = solid_cells(&full_case, &mesh);
    // the phase-change interfaces ([`crate::phase`]): per cell zone the
    // interfaces it is the liquid (0) or the vapour (1) side of
    crate::phase::validate(&full_case)?;
    let mut phase_sides: Vec<(String, [String; 2], [Vec<bool>; 2])> = Vec::new();
    for (name, i) in &full_case.interfaces {
        if i.phase_change.is_none() {
            continue;
        }
        let side = |r: &str| -> Vec<bool> {
            let zones = full_case.regions.get(r).map(|x| &x.zones);
            mesh.zones
                .iter()
                .map(|z| zones.is_some_and(|zs| zs.contains(z)))
                .collect()
        };
        let [l, v] = &i.regions;
        phase_sides.push((
            name.clone(),
            crate::phase::wall_names(name, l, v),
            [side(l), side(v)],
        ));
    }
    // the thin walls between two fluids, likewise
    let n_phase = phase_sides.len();
    for (name, sides) in crate::fluids::thin_walls(&full_case) {
        let side = |r: &str| -> Vec<bool> {
            let zones = &full_case.regions[r].zones;
            mesh.zones.iter().map(|z| zones.contains(z)).collect()
        };
        let [a, b] = sides;
        crate::need!(
            full_case.radiation.is_none(),
            RAD_CONFIG,
            "[radiation] with a thin wall between two fluids ([interfaces.{name}]) is not in this \
             version: give the wall cells (a solid region)"
        );
        let walls = [a, b].map(|r| interface_name(&format!("{name}-{r}")));
        for w in &walls {
            if mesh.boundary(w).is_some() || full_case.regions.contains_key(&w[INTERFACE.len()..]) {
                return Err(crate::diag::err(crate::diag::Diagnostic::new(
                    crate::diag::CHT_INTERFACE,
                    format!(
                        "[interfaces.{name}]: the name `{w}` of one side of the thin wall is \
                         taken by a boundary or a region; rename the interface"
                    ),
                )));
            }
        }
        phase_sides.push((name.to_string(), walls, [side(a), side(b)]));
    }
    // (the walls of the two sides, whether the owner is the first, whether
    // it is a phase-change interface)
    let phase_of = |o: usize, n: usize| -> Option<(&[String; 2], bool, bool)> {
        let (zo, zn) = (mesh.cell_zone[o] as usize, mesh.cell_zone[n] as usize);
        phase_sides
            .iter()
            .enumerate()
            .find_map(|(i, (_, names, [l, v]))| {
                if l[zo] && v[zn] {
                    Some((names, true, i < n_phase))
                } else if v[zo] && l[zn] {
                    Some((names, false, i < n_phase))
                } else {
                    None
                }
            })
    };
    let mut phase_walls: Vec<String> = Vec::new();
    let mut phase_faces: Vec<u32> = Vec::new();
    let mut thin_names: Vec<String> = Vec::new();
    let mut thin_faces: Vec<u32> = Vec::new();
    let nc = mesh.n_cells;
    let mut local = vec![u32::MAX; nc];
    let mut cell = Vec::new();
    for c in 0..nc {
        if solid[c].is_none() {
            local[c] = cell.len() as u32;
            cell.push(c as u32);
        }
    }
    crate::need!(
        !cell.is_empty(),
        ENE_UNSUPPORTED,
        "every cell is in a solid region: the flow needs fluid cells (a solid-only case is \
         not in this version)"
    );
    // nodes of the fluid cells, in the order of the full mesh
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
    // merged cut cells may share several faces with a neighbour (D228)
    b.allow_shared_pairs();
    b.set_zones(
        mesh.zones.clone(),
        cell.iter().map(|&c| mesh.cell_zone[c as usize]).collect(),
    );
    for p in &mesh.boundaries {
        if p.range().any(|f| solid[mesh.owner[f] as usize].is_none()) {
            b.declare_boundary(&p.name);
        }
    }
    let ni = mesh.n_interior_faces();
    // periodic pairs through solid regions: the periodic faces of the
    // fluid cells become boundary faces of their side again and are
    // paired anew on the fluid view; those of the solids stay in the full
    // mesh, where the energy equation conducts across them
    let mut fluid_pairs: Vec<usize> = Vec::new();
    if let Some(per) = &mesh.periodic {
        for f in per.start..ni {
            let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
            let k = per.pair[f - per.start] as usize;
            let pr = &per.pairs[k];
            match (&solid[o], &solid[n]) {
                (None, None) => {
                    if !fluid_pairs.contains(&k) {
                        fluid_pairs.push(k);
                        b.declare_boundary(&pr.a);
                        b.declare_boundary(&pr.b);
                    }
                }
                (Some(a), Some(c)) if a == c => {}
                (so, sn) => {
                    let label = |r: &Option<String>| {
                        r.as_ref()
                            .map_or_else(|| "the fluid".to_string(), |r| format!("solid `{r}`"))
                    };
                    return Err(crate::diag::err(crate::diag::Diagnostic::new(
                        crate::diag::ENE_UNSUPPORTED,
                        format!(
                            "periodic pair `{}`–`{}`: a face of {} meets a face of {} across \
                             the pair (face at {:?}); the regions must repeat on both sides",
                            pr.a,
                            pr.b,
                            label(so),
                            label(sn),
                            crate::fluids::face_centroid(&mesh, f)
                        ),
                    )));
                }
            }
        }
        fluid_pairs.sort_unstable();
    }
    // (insertion order) full face and flip
    let mut inserted: Vec<(u32, bool)> = Vec::new();
    let mut interfaces = Vec::new();
    let remap = |nodes: &[u32], rev: bool| -> Vec<u32> {
        let mut v: Vec<u32> = nodes.iter().map(|&n| node[n as usize]).collect();
        if rev {
            v[1..].reverse();
        }
        v
    };
    let per_start = mesh.periodic_start();
    for f in 0..mesh.n_faces() {
        let o = mesh.owner[f] as usize;
        if f >= per_start && f < ni {
            if solid[o].is_none() {
                let per = mesh.periodic.as_ref().expect("periodic faces");
                let pr = &per.pairs[per.pair[f - per_start] as usize];
                let name = if pr.a_faces.contains(&f) {
                    &pr.a
                } else {
                    &pr.b
                };
                b.add_boundary(&remap(mesh.face(f), false), local[o], name);
                inserted.push((f as u32, false));
            }
        } else if f < ni {
            let n = mesh.neighbour[f] as usize;
            match (&solid[o], &solid[n]) {
                (None, None) if phase_of(o, n).is_some() => {
                    // a phase-change face: a wall of the liquid and a wall
                    // of the vapour; a thin wall: a wall of each fluid
                    let (names, owner_liquid, phase) = phase_of(o, n).expect("checked");
                    let walls = if phase {
                        &mut phase_walls
                    } else {
                        &mut thin_names
                    };
                    for name in names {
                        if !walls.contains(name) {
                            walls.push(name.clone());
                            b.declare_boundary(name);
                        }
                    }
                    let (own, nb) = if owner_liquid {
                        (&names[0], &names[1])
                    } else {
                        (&names[1], &names[0])
                    };
                    b.add_boundary(&remap(mesh.face(f), false), local[o], own);
                    inserted.push((f as u32, false));
                    b.add_boundary(&remap(mesh.face(f), true), local[n], nb);
                    inserted.push((f as u32, true));
                    if phase {
                        phase_faces.push(f as u32);
                    } else {
                        thin_faces.push(f as u32);
                    }
                }
                (None, None) => {
                    b.add_interior(&remap(mesh.face(f), false), local[o], local[n]);
                    inserted.push((f as u32, false));
                }
                (None, Some(r)) | (Some(r), None) => {
                    let name = interface_name(r);
                    if mesh.boundary(&name).is_some() {
                        return Err(crate::diag::err(crate::diag::Diagnostic::new(
                            crate::diag::ENE_UNSUPPORTED,
                            format!(
                                "the mesh has a boundary `{name}`: the name of the interface \
                                 of solid region `{r}` is taken; rename the boundary"
                            ),
                        )));
                    }
                    if !interfaces.contains(&name) {
                        interfaces.push(name.clone());
                    }
                    let rev = solid[o].is_some();
                    let fluid_cell = if rev { n } else { o };
                    b.add_boundary(&remap(mesh.face(f), rev), local[fluid_cell], &name);
                    inserted.push((f as u32, rev));
                }
                (Some(_), Some(_)) => {}
            }
        } else if solid[o].is_none() {
            let p = mesh.boundary_of(f).expect("a boundary face");
            b.add_boundary(
                &remap(mesh.face(f), false),
                local[o],
                &mesh.boundaries[p].name,
            );
            inserted.push((f as u32, false));
        }
    }
    let (fluid, order) = b
        .finish_with_order()
        .map_err(|e| anyhow!("fluid view: {e}"))?;
    let mut face: Vec<u32> = order.iter().map(|&i| inserted[i as usize].0).collect();
    let mut flip: Vec<bool> = order.iter().map(|&i| inserted[i as usize].1).collect();
    // the fluid's periodic pairs, with the translations of the full mesh
    let fluid = match &mesh.periodic {
        Some(per) if !fluid_pairs.is_empty() => {
            let specs: Vec<foehncraft_mesh::periodic::PairSpec> = fluid_pairs
                .iter()
                .map(|&k| foehncraft_mesh::periodic::PairSpec {
                    a: per.pairs[k].a.clone(),
                    b: per.pairs[k].b.clone(),
                    translation: per.pairs[k]
                        .rotation
                        .is_none()
                        .then_some(per.pairs[k].translation),
                    rotation: per.pairs[k].rotation,
                })
                .collect();
            let (m, ord) = foehncraft_mesh::periodic::pair_with_order(&fluid, &specs)
                .map_err(|e| anyhow!("fluid view: {e}"))?;
            face = ord.iter().map(|&i| face[i]).collect();
            flip = ord.iter().map(|&i| flip[i]).collect();
            m
        }
        _ => fluid,
    };
    let fgeo = Geometry::compute(&fluid);
    // the case of the flow: the boundaries of the fluid view, the
    // interfaces as walls at rest
    let mut fc = full_case.clone();
    fc.boundary.retain(|name, _| {
        fluid.boundaries.iter().any(|p| &p.name == name)
            || fluid
                .periodic
                .as_ref()
                .is_some_and(|p| p.pair_of(name).is_some())
    });
    for name in interfaces.iter().chain(&thin_names) {
        let wall: crate::bc::BoundaryCondition =
            toml::from_str("type = \"wall\"").map_err(|e| anyhow!("interface wall: {e}"))?;
        fc.boundary.insert(name.clone(), wall);
    }
    for name in &phase_walls {
        // walls with the mass flux of the phase change (set per face by
        // the coupling, [`crate::phase`])
        let wall: crate::bc::BoundaryCondition = toml::from_str("type = \"wall\"\nmass_flux = 0.0")
            .map_err(|e| anyhow!("phase-change wall: {e}"))?;
        fc.boundary.insert(name.clone(), wall);
    }
    fc.regions.retain(|_, r| r.kind != RegionKind::Solid);
    fc.fluid_view = Some(Arc::new(FluidView {
        full_case,
        mesh,
        geo,
        cell,
        face,
        flip,
        solid,
        interfaces,
        thin_faces,
        phase_faces,
    }));
    Ok((fc, fluid, fgeo))
}

impl FluidView {
    /// Face values of the fluid view on the faces of the full mesh (`sign`:
    /// flip the sign on reversed faces, for fluxes), `fill` elsewhere.
    pub fn faces_to_full(&self, v: &[f64], sign: bool, fill: f64) -> Vec<f64> {
        let mut out = vec![fill; self.mesh.n_faces()];
        for (i, (&f, &r)) in self.face.iter().zip(&self.flip).enumerate() {
            out[f as usize] = if sign && r { -v[i] } else { v[i] };
        }
        out
    }

    /// Cell values of the fluid view on the cells of the full mesh, `fill`
    /// in the solids.
    pub fn cells_to_full(&self, v: &[f64], fill: f64) -> Vec<f64> {
        let mut out = vec![fill; self.mesh.n_cells];
        for (i, &c) in self.cell.iter().enumerate() {
            out[c as usize] = v[i];
        }
        out
    }

    /// Face values of the full mesh on the faces of the fluid view.
    pub fn faces_from_full(&self, v: &[f64]) -> Vec<f64> {
        self.face.iter().map(|&f| v[f as usize]).collect()
    }

    /// Boundary-face values of the fluid view (in its boundary-face order)
    /// on the boundary faces of the full mesh, `fill` elsewhere.
    pub fn boundary_faces_to_full(&self, v: &[f64], fluid_ni: usize, fill: f64) -> Vec<f64> {
        let ni = self.mesh.n_interior_faces();
        let mut out = vec![fill; self.mesh.n_boundary_faces()];
        for (i, &f) in self.face[fluid_ni..].iter().enumerate() {
            let f = f as usize;
            if f >= ni {
                out[f - ni] = v[i];
            }
        }
        out
    }
}

/// The energy equation of a conjugate heat transfer case: a flow object
/// on the full mesh that only solves the energy equation, fed with the
/// mass flux, the velocity gradients and the viscosity of the fluid view.
pub struct Cht {
    /// The energy view (the full mesh).
    pub fe: crate::simplec::Flow,
    /// The maps between the views.
    pub view: Arc<FluidView>,
    /// The turbulent coupling of the energy view (stage 7d5), set up at
    /// the first energy solve of a turbulent flow.
    turb: Option<ChtTurb>,
    /// Thermal radiation of gas regions (R1b).
    radiation: Option<Box<crate::radiation::Coupling>>,
}

/// The turbulence of the fluid view in the energy view (stage 7d5): the
/// turbulent conductivity c_p μ_t/Pr_t on the fluid faces, the thermal
/// wall function on the walls of the fluid that are boundaries of the full
/// mesh, and the y⁺ of the interface faces, where the wall function goes
/// in series with the solid half cell ([`crate::scalar::InterfaceWall`]).
struct ChtTurb {
    /// Laminar μ per face of the full mesh (1 in the solids).
    mu: crate::device::Buf,
    /// μ_eff per face of the full mesh for the turbulent conductivity: 0 on
    /// the interfaces and in the solids, so that no μ_t is added there.
    mu_eff: crate::device::Buf,
    /// 1 on the fluid's walls, per boundary face of the full mesh.
    wall: crate::device::Buf,
    /// y* per wall face of the full mesh.
    y_plus: crate::device::Buf,
    y_floor: f64,
    /// Per wall face of the full mesh: the wall face of the fluid view.
    outer: Vec<usize>,
    /// Per interface face: the wall face and the face of the fluid view.
    iface: Vec<(usize, usize)>,
    /// The interface faces with their geometry (y* and μ are set per
    /// iteration).
    walls: crate::scalar::InterfaceWall,
}

impl ChtTurb {
    /// The coupling of the walls of the fluid view `fl` (with its
    /// turbulence model) onto the full mesh of `view`.
    fn new(
        fl: &crate::simplec::Flow,
        fe: &mut crate::simplec::Flow,
        view: &FluidView,
    ) -> Result<Option<Self>> {
        let Some(t) = fl.turbulence.as_ref() else {
            return Ok(None);
        };
        let tc = t.scalar_coupling(fl.dev.as_ref());
        let (faces, y) = t.wall_faces();
        let (mesh, geo) = (&view.mesh, &view.geo);
        let ni = mesh.n_interior_faces();
        let mut outer: Vec<(u32, usize)> = Vec::new();
        let mut iface = Vec::new();
        let mut walls = crate::scalar::InterfaceWall {
            y_floor: tc.y_floor,
            ..Default::default()
        };
        for (j, &fv) in faces.iter().enumerate() {
            let fv = fv as usize;
            let full = view.face[fv];
            if (full as usize) >= ni {
                outer.push((full, j));
            } else {
                let f = full as usize;
                let (s, _) = geo.normal_area(f);
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let dn: f64 = (0..3)
                    .map(|k| (geo.cell_centroid[n][k] - geo.cell_centroid[o][k]) * s[k])
                    .sum();
                iface.push((j, fv));
                walls.faces.push(full);
                walls.fluid_owner.push(!view.flip[fv]);
                walls.y.push(y[j]);
                walls.dn.push(dn);
            }
        }
        outer.sort_unstable();
        // the device arrays of the wall faces of the full mesh (face order)
        let mut stat = crate::device::WallStatic::default();
        let mut cells: Vec<(u32, u32)> = Vec::new();
        for (i, &(f, _)) in outer.iter().enumerate() {
            stat.faces.push(f);
            cells.push((mesh.owner[f as usize], i as u32));
        }
        cells.sort_unstable();
        for (k, &(c, i)) in cells.iter().enumerate() {
            if k == 0 || cells[k - 1].0 != c {
                stat.cells.push(c);
                stat.ptr.push(k as u32);
            }
            stat.slots.push(i);
        }
        stat.ptr.push(cells.len() as u32);
        fe.dev.wall_setup(&stat)?;
        let nb = mesh.n_boundary_faces();
        let mut mask = vec![0.0; nb];
        for &(f, _) in &outer {
            mask[f as usize - ni] = 1.0;
        }
        let nf = mesh.n_faces();
        let dev = fe.dev.as_mut();
        let wall = dev.alloc(nb)?;
        dev.upload(wall, &mask)?;
        let y_plus = dev.alloc(outer.len().max(1))?;
        Ok(Some(Self {
            mu: dev.alloc(nf)?,
            mu_eff: dev.alloc(nf)?,
            wall,
            y_plus,
            y_floor: tc.y_floor,
            outer: outer.iter().map(|&(_, j)| j).collect(),
            iface,
            walls,
        }))
    }
}

/// The temperature fields of the energy view of a conjugate case with the
/// device they live on (their time levels, kept and rewound states follow
/// those of the flow, stage 7d6).
pub(crate) fn energy_fields(
    fl: &mut crate::simplec::Flow,
) -> Option<(
    &mut crate::scalar::Scalars,
    &mut dyn crate::device::FlowDevice,
)> {
    let c = fl.cht.as_deref_mut()?;
    let fe = &mut c.fe;
    Some((fe.scalars.as_mut()?, fe.dev.as_mut()))
}

/// The energy equation of a conjugate case, or else of the flow itself
/// (a porous matrix with a temperature of its own, the frozen-flow march
/// of porous plan PM3).
pub(crate) fn energy_fields_any(
    fl: &mut crate::simplec::Flow,
) -> Option<(
    &mut crate::scalar::Scalars,
    &mut dyn crate::device::FlowDevice,
)> {
    if fl.cht.is_some() {
        return energy_fields(fl);
    }
    let dev = fl.dev.as_mut();
    let sc = fl.scalars.as_mut()?;
    Some((sc, dev))
}

/// The end of a time step for the records of a casting
/// ([`crate::casting`]) and for its solute ([`crate::segregation`]).
pub(crate) fn casting_step(fl: &mut crate::simplec::Flow, time: f64, dt: f64) -> Result<()> {
    let solute = energy_fields_any(fl).is_some_and(|(sc, _)| sc.has_solute());
    if solute {
        let flux = match fl.cht.as_deref_mut() {
            Some(c) => c.fe.dev.download(c.fe.f.mass_flux)?,
            None => fl.dev.download(fl.f.mass_flux)?,
        };
        if let Some((sc, _)) = energy_fields_any(fl) {
            sc.solute_step(&flux, dt);
        }
        // the force of the melt as the solute now lies: the next step reads
        // it before its energy equation refreshes it, and so does a run
        // that starts from the restart file of this step
        fl.refresh_buoyancy()?;
    }
    match energy_fields_any(fl) {
        Some((sc, dev)) => sc.casting_step(dev, time, dt),
        None => Ok(()),
    }
}

/// The energy equation of a conjugate case for a restart file: the
/// temperature on the full mesh, its level before (transient) and the
/// states of the cycle-averaged loop and of the frozen-flow march, if
/// given; `None` for a case without solids.
pub(crate) fn restart_part(
    fl: &mut crate::simplec::Flow,
    cycle: Option<Vec<u8>>,
    frozen: Option<Vec<u8>>,
) -> anyhow::Result<Option<crate::restart::ChtRestart>> {
    let Some(c) = fl.cht.as_deref() else {
        return Ok(None);
    };
    let cell_id = c.view.mesh.cell_id[..c.view.mesh.n_cells].to_vec();
    let viscosity = fl.phys.mu_face.as_deref().cloned().filter(|_| {
        c.fe.scalars
            .as_ref()
            .is_some_and(|s| s.energy_viscosity_follows())
    });
    let Some((sc, dev)) = energy_fields(fl) else {
        return Ok(None);
    };
    let states = sc.states(dev)?;
    // the matrix of porous regions (porous plan PM3)
    let matrix = states
        .iter()
        .find(|s| s.name == crate::porous_energy::FIELD)
        .cloned();
    let liquid = states
        .iter()
        .find(|s| s.name == crate::melting::FIELD)
        .map(|s| {
            let f = s.phi.clone();
            (f.clone(), s.old.clone().unwrap_or(f))
        });
    let solute = states
        .iter()
        .find(|s| s.name == crate::segregation::FIELD)
        .map(|s| {
            let c = s.phi.clone();
            (c.clone(), s.old.clone().unwrap_or(c))
        });
    let casting: Vec<_> = crate::casting::FIELDS
        .iter()
        .filter_map(|n| states.iter().find(|s| s.name == *n))
        .flat_map(|s| std::iter::once(s.phi.clone()).chain(s.old.clone()))
        .collect();
    let Some(st) = states.into_iter().find(|s| s.name == crate::energy::FIELD) else {
        return Ok(None);
    };
    let (matrix, matrix_old) = match matrix {
        Some(m) => (Some(m.phi), m.old),
        None => (None, None),
    };
    Ok(Some(crate::restart::ChtRestart {
        matrix,
        matrix_old,
        liquid,
        solute,
        casting,
        cell_id,
        t: st.phi,
        t_old: st.old,
        psi: st.psi,
        cycle,
        frozen,
        viscosity,
    }))
}

/// Loads the temperature of a conjugate case from a restart file (mapped
/// by the identities of the full mesh); a conjugate case needs it, a case
/// without solids ignores it.
pub(crate) fn load_restart(
    fl: &mut crate::simplec::Flow,
    r: Option<&crate::restart::ChtRestart>,
    path: &std::path::Path,
) -> anyhow::Result<()> {
    let Some(c) = fl.cht.as_deref() else {
        return Ok(());
    };
    let Some(r) = r else {
        anyhow::bail!(
            "{} holds no temperatures of the solids (written by a run without solid regions or \
             by an older version); a conjugate case needs them",
            path.display()
        );
    };
    let ids = &c.view.mesh.cell_id[..c.view.mesh.n_cells];
    anyhow::ensure!(
        r.cell_id.len() == ids.len(),
        "{}: the restart file has {} cells of the full mesh, the case {}",
        path.display(),
        r.cell_id.len(),
        ids.len()
    );
    let map: Option<Vec<usize>> = if r.cell_id == ids {
        None
    } else {
        let pos: std::collections::HashMap<u64, usize> =
            r.cell_id.iter().enumerate().map(|(i, &g)| (g, i)).collect();
        Some(
            ids.iter()
                .map(|g| pos.get(g).copied())
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| {
                    anyhow!(
                        "{}: the restart file belongs to another mesh",
                        path.display()
                    )
                })?,
        )
    };
    let remap = |v: &[f64]| match &map {
        Some(m) => m.iter().map(|&i| v[i]).collect(),
        None => v.to_vec(),
    };
    let st = crate::scalar::ScalarState {
        name: crate::energy::FIELD.into(),
        phi: remap(&r.t),
        old: r.t_old.as_deref().map(remap),
        psi: r.psi.as_deref().map(remap),
        wall: None,
    };
    let mut states = vec![st];
    // the matrix of porous regions (porous plan PM3); an older file without
    // it leaves the matrix at its start values
    if let Some(m) = &r.matrix {
        states.push(crate::scalar::ScalarState {
            name: crate::porous_energy::FIELD.into(),
            phi: remap(m),
            old: r.matrix_old.as_deref().map(remap),
            psi: None,
            wall: None,
        });
    }
    if let Some((f, o)) = &r.liquid {
        states.push(crate::scalar::ScalarState {
            name: crate::melting::FIELD.into(),
            phi: remap(f),
            old: Some(remap(o)),
            psi: None,
            wall: None,
        });
    }
    if let Some((c, path)) = &r.solute {
        states.push(crate::scalar::ScalarState {
            name: crate::segregation::FIELD.into(),
            phi: remap(c),
            old: Some(remap(path)),
            psi: None,
            wall: None,
        });
    }
    if r.casting.len() == 2 * crate::casting::FIELDS.len() {
        for (i, name) in crate::casting::FIELDS.iter().enumerate() {
            states.push(crate::scalar::ScalarState {
                name: name.to_string(),
                phi: remap(&r.casting[2 * i]),
                old: Some(remap(&r.casting[2 * i + 1])),
                psi: None,
                wall: None,
            });
        }
    }
    if let Some((sc, dev)) = energy_fields(fl) {
        sc.load(dev, &states)?;
    }
    // the density of these temperatures (the flow state is loaded before
    // them: its density was that of the start temperature)
    if fl.density.is_some() {
        fl.refresh_density()?;
    }
    // μ(T) as the energy last passed it to the flow (else the first
    // momentum solve would take the viscosity of the case temperature)
    if let Some(mu) = &r.viscosity
        && mu.len() == fl.disc.n_faces
    {
        let target = match fl.turbulence.as_ref() {
            Some(t) => t.scalar_coupling(fl.dev.as_ref()).mu,
            None => fl.dev.face_viscosity(),
        };
        fl.dev.upload(target, mu)?;
        fl.phys.mu_face = Some(Arc::new(mu.clone()));
    }
    Ok(())
}

/// Attaches the energy equation on the full mesh to the flow of the fluid
/// view.
pub fn attach(fl: &mut crate::simplec::Flow, view: Arc<FluidView>) -> Result<()> {
    let full = &view.full_case;
    let (mesh, geo) = (&view.mesh, &view.geo);
    let phys = crate::case::physics(full)?;
    let values = full.compiled_boundaries()?;
    let at = crate::bc::At {
        analytic: None,
        values: &values,
        t: 0.0,
        turning: &full.turning(),
        hydrostatic: crate::buoyancy::hydrostatic(full),
    };
    let arrays = crate::bc::arrays(mesh, geo, &full.boundary, phys.rho, at)?;
    let disc = crate::simplec::discretisation(mesh, geo, &arrays)?;
    let phys = crate::case::physics_on(full, &phys, mesh, geo)?;
    // (the settings are those of the case, checked as transient or steady
    // with it; the energy view takes only its energy and scalar parts)
    let mut fe = crate::simplec::Flow::on(
        disc,
        arrays,
        phys,
        full.solver.clone(),
        full.time.is_some(),
        None,
        &crate::simplec::Target {
            device: full.run.backend.clone(),
            threads: full.run.threads,
            ptx: full.run.ptx.clone(),
            ranks: None,
        },
    )?;
    let nc = fe.disc.n_cells;
    fe.initialise(&foehncraft_fv::disc::Soa3::zeros(nc), &vec![0.0; nc])?;
    crate::scalar::attach(&mut fe, full, mesh, geo)?;
    let radiation = match &full.radiation {
        Some(_) => {
            let t0 = vec![0.0; mesh.n_cells];
            let (mat_cell, regions, _) = fe
                .scalars
                .as_ref()
                .and_then(|s| s.energy_cell_materials(&t0))
                .ok_or_else(|| anyhow!("[radiation] needs the energy equation"))?;
            crate::radiation::Coupling::build(full, mesh, &mat_cell, &regions)?.map(Box::new)
        }
        None => None,
    };
    fl.cht = Some(Box::new(Cht {
        fe,
        view,
        turb: None,
        radiation,
    }));
    Ok(())
}

/// Whether the radiation of a conjugate case lets a steady run stop (R1b,
/// [`crate::radiation::Coupling::settled`]); true without radiation.
pub fn radiation_settled(fl: &crate::simplec::Flow) -> bool {
    radiation_of(fl).is_none_or(|r| r.settled())
}

/// The radiation summary of a case with `[radiation]` (R1b; a case
/// without solid regions too, BFB-3a).
pub fn radiation_summary(fl: &crate::simplec::Flow) -> Option<crate::radiation::RadiationSummary> {
    radiation_of(fl).map(|r| r.summary().clone())
}

/// The radiation of a case: that of the energy view of a conjugate case,
/// or that on the flow's own mesh (BFB-3a).
pub(crate) fn radiation_of(fl: &crate::simplec::Flow) -> Option<&crate::radiation::Coupling> {
    match fl.cht.as_deref() {
        Some(c) => c.radiation.as_deref(),
        None => fl.radiation.as_deref().map(|r| &r.coupling),
    }
}

/// The energy solve of an outer iteration: the fluxes of the fluid view
/// onto the full mesh, the solve there, μ(T) back to the fluid view.
pub fn solve(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
    res: &mut crate::simplec::Residuals,
) -> Result<()> {
    solve_with(fl, step, res, true)
}

/// [`solve`]; `back`: μ(T) goes back to the fluid view (false: a solve
/// that measures and leaves the flow alone, D213).
pub(crate) fn solve_with(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
    res: &mut crate::simplec::Residuals,
    back: bool,
) -> Result<()> {
    solve_with_flux(fl, step, res, back, None)
}

/// [`solve_with`]; `flux`: the face mass flux of the fluid view to convect
/// with in place of the current one (the cycle-mean flux of the mean-flow
/// model of the cycle loop, D204).
pub(crate) fn solve_with_flux(
    fl: &mut crate::simplec::Flow,
    step: Option<crate::scalar::StepTime>,
    res: &mut crate::simplec::Residuals,
    back: bool,
    flux: Option<&[f64]>,
) -> Result<()> {
    let mut c = fl.cht.take().expect("a conjugate heat transfer case");
    let r = (|| -> Result<()> {
        let v = c.view.clone();
        let fe = &mut c.fe;
        let m = match flux {
            Some(f) => f.to_vec(),
            None => {
                let conv = fl.convecting_flux()?;
                fl.dev.download(conv)?
            }
        };
        let mut m_full = v.faces_to_full(&m, true, 0.0);
        // the mass through a phase-change face enters the energy equation
        // as the sources of its two sides ([`crate::phase`])
        for &f in &v.phase_faces {
            m_full[f as usize] = 0.0;
        }
        fe.dev.upload(fe.f.mass_flux, &m_full)?;
        // only the viscous dissipation reads the velocity gradient, only it,
        // a turbulence model and the first μ(T) read the viscosity (D498
        // stage D)
        let heats = (fe.scalars.as_ref()).is_some_and(|s| s.energy_heats_viscously());
        if heats {
            for i in 0..3 {
                for (src, dst) in fl.f.grad_u[i].all().into_iter().zip(fe.f.grad_u[i].all()) {
                    let g = fl.dev.download(src)?;
                    fe.dev.upload(dst, &v.cells_to_full(&g, 0.0))?;
                }
            }
        }
        let known = (fe.scalars.as_ref()).is_some_and(|s| s.energy_viscosity().is_some());
        let mu = if heats || fl.turbulence.is_some() || !known {
            let mu = fl.dev.download(fl.dev.face_viscosity())?;
            let target = fe.dev.face_viscosity();
            fe.dev.upload(target, &v.faces_to_full(&mu, false, 0.0))?;
            mu
        } else {
            Vec::new()
        };
        // a turbulent flow (stage 7d5): μ, μ_eff and y* of the fluid view
        // on the full mesh, the interface faces with their y* and μ
        if c.turb.is_none() && fl.turbulence.is_some() {
            c.turb = ChtTurb::new(fl, fe, &v)?;
        }
        let mut coupling = None;
        let mut lam_target = fl.dev.face_viscosity();
        if let (Some(ct), Some(t)) = (c.turb.as_mut(), fl.turbulence.as_ref()) {
            let tc = t.scalar_coupling(fl.dev.as_ref());
            lam_target = tc.mu;
            let lam = fl.dev.download(tc.mu)?;
            let ys = match tc.y_plus {
                Some(b) => fl.dev.download(b)?,
                None => Vec::new(),
            };
            fe.dev.upload(ct.mu, &v.faces_to_full(&lam, false, 1.0))?;
            let mut me = v.faces_to_full(&mu, false, 0.0);
            for &f in &ct.walls.faces {
                me[f as usize] = 0.0;
            }
            fe.dev.upload(ct.mu_eff, &me)?;
            if !ct.outer.is_empty() {
                let yo: Vec<f64> = ct.outer.iter().map(|&j| ys[j]).collect();
                fe.dev.upload(ct.y_plus, &yo)?;
            }
            ct.walls.y_star = ct.iface.iter().map(|&(j, _)| ys[j]).collect();
            ct.walls.mu = ct.iface.iter().map(|&(_, fv)| lam[fv]).collect();
            if let Some(sc) = fe.scalars.as_mut() {
                sc.set_energy_interfaces(ct.walls.clone());
            }
            coupling = Some(crate::scalar::TurbCoupling {
                mu: ct.mu,
                mu_eff: ct.mu_eff,
                wall: ct.wall,
                y_plus: (!ct.outer.is_empty()).then_some(ct.y_plus),
                y_floor: ct.y_floor,
            });
        }
        if let Some(r) = c.radiation.as_deref_mut() {
            r.update(fe, &v.mesh, &v.geo)?;
        }
        fe.solve_scalar_fields(step, res, coupling)?;
        // μ(T) back to the fluid view: the face viscosity of a laminar
        // flow, the laminar viscosity of a turbulence model (which adds μ_t)
        if let (true, Some(mu)) = (back, fe.scalars.as_ref().and_then(|s| s.energy_viscosity())) {
            let mut back = v.faces_from_full(mu);
            // each side of a thin wall has the viscosity of its own fluid
            // at its own wall temperature
            if !v.thin_faces.is_empty() {
                let thin: std::collections::HashSet<u32> = v.thin_faces.iter().copied().collect();
                let (at, faces): (Vec<usize>, Vec<(u32, bool)>) = (v.face.iter().zip(&v.flip))
                    .enumerate()
                    .filter(|(_, (f, _))| thin.contains(f))
                    .map(|(i, (&f, &flip))| (i, (f, flip)))
                    .unzip();
                let own = (fe.scalars.as_ref()).and_then(|s| s.energy_wall_viscosity(&faces));
                for (i, x) in at.into_iter().zip(own.into_iter().flatten()) {
                    back[i] = x;
                }
            }
            fl.dev.upload(lam_target, &back)?;
            fl.phys.mu_face = Some(Arc::new(back));
        }
        Ok(())
    })();
    fl.cht = Some(c);
    r
}

/// The scalar summaries of a conjugate heat transfer case: those of the
/// full mesh, with the interfaces as boundaries (the heat flow into the
/// fluid).
pub fn summaries(
    fl: &mut crate::simplec::Flow,
    dim: u8,
    t: f64,
) -> Result<Vec<crate::scalar::ScalarSummary>> {
    let c = fl.cht.as_mut().expect("a conjugate heat transfer case");
    let v = c.view.clone();
    let mut out = crate::scalar::summaries(&mut c.fe, &v.full_case, &v.mesh, &v.geo, dim, t)?;
    let Some(sc) = c.fe.scalars.as_ref() else {
        return Ok(out);
    };
    let faces = sc.energy_interfaces();
    let regions = sc.energy_interface_regions();
    if let Some(s) = out.iter_mut().find(|s| s.name == crate::energy::FIELD) {
        for ((name, q, area, mean), r) in faces.into_iter().zip(regions) {
            s.boundaries.push(crate::scalar::ScalarBoundarySummary {
                boundary: name,
                mean,
                mixed_mean: None,
                flux: if area > 0.0 { q / area } else { 0.0 },
                heat_flow: Some(q),
                enthalpy_flow: None,
                interface: Some(r),
            });
        }
    }
    Ok(out)
}

/// The solution on the full mesh for the output: velocity, pressure and
/// mass flux of the fluid view (zero in the solids), the temperature of
/// the energy view.
pub fn full_state(
    fl: &mut crate::simplec::Flow,
    fluid: &crate::simplec::State,
) -> Result<crate::simplec::State> {
    let c = fl.cht.as_mut().expect("a conjugate heat transfer case");
    let v = &c.view;
    let mut s = c.fe.state()?;
    let fni = fluid.mass_flux.len() - fluid.pb.len();
    for (dst, src) in [
        (&mut s.u.x, &fluid.u.x),
        (&mut s.u.y, &fluid.u.y),
        (&mut s.u.z, &fluid.u.z),
        (&mut s.p, &fluid.p),
    ] {
        *dst = v.cells_to_full(src, 0.0);
    }
    for i in 0..3 {
        for (dst, src) in [
            (&mut s.grad_u[i].x, &fluid.grad_u[i].x),
            (&mut s.grad_u[i].y, &fluid.grad_u[i].y),
            (&mut s.grad_u[i].z, &fluid.grad_u[i].z),
        ] {
            *dst = v.cells_to_full(src, 0.0);
        }
    }
    for (dst, src) in [
        (&mut s.grad_p.x, &fluid.grad_p.x),
        (&mut s.grad_p.y, &fluid.grad_p.y),
        (&mut s.grad_p.z, &fluid.grad_p.z),
    ] {
        *dst = v.cells_to_full(src, 0.0);
    }
    s.mass_flux = v.faces_to_full(&fluid.mass_flux, true, 0.0);
    for (dst, src) in [
        (&mut s.ub.x, &fluid.ub.x),
        (&mut s.ub.y, &fluid.ub.y),
        (&mut s.ub.z, &fluid.ub.z),
        (&mut s.pb, &fluid.pb),
    ] {
        *dst = v.boundary_faces_to_full(src, fni, 0.0);
    }
    s.turbulence = fluid
        .turbulence
        .as_ref()
        .map(|t| full_turbulence(v, t, fni));
    Ok(s)
}

/// The turbulence of the fluid view on the full mesh for the output: k, ω
/// or ε, ν_t and the rest are 0 in the solids.
fn full_turbulence(
    v: &FluidView,
    t: &crate::turbulence::TurbState,
    fni: usize,
) -> crate::turbulence::TurbState {
    let cells = |x: &[f64]| v.cells_to_full(x, 0.0);
    let faces = |x: &[f64]| v.boundary_faces_to_full(x, fni, 0.0);
    crate::turbulence::TurbState {
        epsilon: t.epsilon,
        k: cells(&t.k),
        omega: cells(&t.omega),
        nu_t: cells(&t.nu_t),
        k_old: None,
        omega_old: None,
        mu_eff: v.faces_to_full(&t.mu_eff, false, 0.0),
        k_b: faces(&t.k_b),
        omega_b: faces(&t.omega_b),
        u_tau: faces(&t.u_tau),
        y_plus: faces(&t.y_plus),
        wall_blending: t.wall_blending.as_deref().map(faces),
        p_modified: cells(&t.p_modified),
        pb_modified: faces(&t.pb_modified),
        wall_distance: if t.wall_distance.is_empty() {
            Vec::new()
        } else {
            cells(&t.wall_distance)
        },
        zeta: t.zeta.as_ref().map(|z| crate::turbulence::ZetaState {
            zeta: cells(&z.zeta),
            f: cells(&z.f),
            zeta_old: None,
            zeta_b: faces(&z.zeta_b),
            f_b: faces(&z.f_b),
            t: cells(&z.t),
        }),
        amg: Vec::new(),
        fr1: t.fr1.as_deref().map(cells),
        hybrid: t
            .hybrid
            .iter()
            .map(|(n, x)| (n.clone(), cells(x)))
            .collect(),
    }
}
