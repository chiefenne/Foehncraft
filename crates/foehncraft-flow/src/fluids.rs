//! Several fluids and materials in one case (D194, stage MF-A).
//!
//! The flow domain is the union of the fluid regions. Fluid cells that are
//! connected through faces form a **fluid part**; parts that touch only
//! through solids (water in the tubes, air on the shell side of a heat
//! exchanger) are separate blocks of the flow matrix: their momentum and
//! pressure rows never couple, one AMG setup serves all of them.
//!
//! - Every fluid region may have a material of its own
//!   (`[regions.<name>] material`) and a temperature of its own at which
//!   that material is evaluated (`temperature`); its density, viscosity,
//!   c_p and k are per-cell (and per-face) fields of the solver.
//! - Fluids of different materials (or temperatures) must not share a
//!   face: that would be a two-phase interface, which needs a multiphase
//!   model (L3), so the case is refused with REG004. Regions of the same
//!   fluid may touch: they are one part.
//! - In a case of several parts every part has its own pressure level: that
//!   of a pressure boundary or, when nothing flows in or out, of a
//!   reference cell. A part with an inlet or an outlet but no pressure
//!   boundary is refused (REG003). With `thermodynamic_pressure =
//!   "closed-volume"` every closed part of a gas keeps its mass and gets
//!   its own p₀.
//! - Two fluid regions that share faces may be parted by a thin wall
//!   (`[interfaces.<name>] thin_wall`, stage MF-D): a plate without cells,
//!   a wall of each fluid. The two regions then count as two fluids, also
//!   of one material.
//! - The log lists the parts, their regions and fluids (REG005).
//! - The turbulence model is that of `[turbulence]`; a fluid region may be
//!   laminar instead (`turbulence = "laminar"`: oil in the tubes beside
//!   turbulent air) and may have a turbulent Prandtl number of its own
//!   (`turbulent_prandtl`, stage MF-C).
//! - With `[energy] density = "variable"` every fluid follows its own
//!   ρ(T) at its own operating pressure (stage MF-B, [`crate::density`]);
//!   a fluid of one number keeps it.

use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use crate::materials::RegionKind;
use crate::turbulence::TurbulenceModel;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use serde::Serialize;

/// The fluid parts of a flow mesh: the part of every cell.
#[derive(Debug, Clone)]
pub struct Parts {
    /// The part of each cell (0..n).
    pub part: Vec<u32>,
    /// Number of parts.
    pub n: usize,
}

/// The connected parts of `mesh` (cells joined by interior and periodic
/// faces), numbered in the order of their first cell.
pub fn parts(mesh: &Mesh) -> Parts {
    let nc = mesh.n_cells;
    let mut up: Vec<u32> = (0..nc as u32).collect();
    fn root(up: &mut [u32], mut c: u32) -> u32 {
        while up[c as usize] != c {
            let g = up[up[c as usize] as usize];
            up[c as usize] = g;
            c = g;
        }
        c
    }
    for f in 0..mesh.n_interior_faces() {
        let (a, b) = (
            root(&mut up, mesh.owner[f]),
            root(&mut up, mesh.neighbour[f]),
        );
        if a != b {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            up[hi as usize] = lo;
        }
    }
    let mut id = vec![u32::MAX; nc];
    let mut part = vec![0u32; nc];
    let mut n = 0u32;
    for (c, pc) in part.iter_mut().enumerate() {
        let r = root(&mut up, c as u32) as usize;
        if id[r] == u32::MAX {
            id[r] = n;
            n += 1;
        }
        *pc = id[r];
    }
    Parts {
        part,
        n: n as usize,
    }
}

/// The fluid of every cell zone of `mesh` (0: the `[fluid]`; `i > 0`: the
/// i-th fluid region with a material or a temperature of its own) and the
/// label of each fluid.
pub fn zone_fluids(case: &FlowCase, mesh: &Mesh) -> (Vec<u32>, Vec<String>) {
    let mut labels = vec![fluid_label(case, None)];
    let mut of_zone = vec![0u32; mesh.zones.len()];
    for (name, r) in &case.regions {
        if r.kind != RegionKind::Fluid || !a_fluid_of_its_own(case, name) {
            continue;
        }
        labels.push(fluid_label(case, Some(name)));
        let i = (labels.len() - 1) as u32;
        for z in &r.zones {
            if let Some(k) = mesh.zones.iter().position(|y| y == z) {
                of_zone[k] = i;
            }
        }
    }
    (of_zone, labels)
}

fn fluid_label(case: &FlowCase, region: Option<&str>) -> String {
    let r = region.and_then(|n| case.regions.get(n));
    let mat = match (region, r.and_then(|r| r.material.clone())) {
        (Some(n), Some(m)) if crate::energy::own_fluid(case, n) => m,
        _ => case
            .fluid
            .material
            .clone()
            .unwrap_or_else(|| "fluid".to_string()),
    };
    let t = r
        .and_then(|r| r.temperature)
        .unwrap_or_else(|| case.fluid.conditions().temperature);
    format!("{mat} at {t} K")
}

/// True when the case has more than one fluid (D194): a fluid region with
/// a material or a temperature of its own.
pub fn several(case: &FlowCase) -> bool {
    case.regions.keys().any(|n| a_fluid_of_its_own(case, n))
}

/// True for a fluid region that the solver treats as a fluid of its own: it
/// has a material or a temperature of its own, or a thin wall parts it from
/// another fluid region ([`thin_walls`]).
pub fn a_fluid_of_its_own(case: &FlowCase, name: &str) -> bool {
    case.regions.get(name).is_some_and(|r| {
        r.kind == RegionKind::Fluid
            && (crate::energy::own_fluid(case, name)
                || r.temperature.is_some()
                || thin_walls(case).any(|(_, w)| w.iter().any(|x| x == name)))
    })
}

/// The thin walls between two fluid regions (D194, stage MF-D): the
/// `[interfaces]` entries with a `thin_wall` between them, and the regions
/// of their two sides. The mesh has no cells of such a wall: its faces are
/// a no-slip wall of each fluid in the flow and carry t/k in the energy
/// equation.
pub fn thin_walls(case: &FlowCase) -> impl Iterator<Item = (&str, &[String; 2])> {
    case.interfaces.iter().filter_map(|(name, i)| {
        let fluid = |n: &String| (case.regions.get(n)).is_some_and(|r| r.kind == RegionKind::Fluid);
        (i.thin_wall.is_some() && i.regions.iter().all(fluid))
            .then_some((name.as_str(), &i.regions))
    })
}

/// True when a fluid region is laminar in a case with a turbulence model
/// (stage MF-C).
pub fn has_laminar_region(case: &FlowCase) -> bool {
    !case.turbulence.is_laminar()
        && case
            .regions
            .values()
            .any(|r| r.turbulence == Some(TurbulenceModel::Laminar))
}

/// The laminar cells of `mesh` in a case with a turbulence model: those of
/// the regions with `turbulence = "laminar"` (stage MF-C); `None` without
/// such a region. A laminar cell next to a turbulent one is refused
/// (REG011): the model of a fluid part is one, laminar or turbulent.
pub fn laminar_cells(case: &FlowCase, mesh: &Mesh) -> Result<Option<Vec<bool>>> {
    if !has_laminar_region(case) {
        return Ok(None);
    }
    let zone: Vec<bool> = mesh
        .zones
        .iter()
        .map(|z| {
            case.regions
                .values()
                .any(|r| r.zones.contains(z) && r.turbulence == Some(TurbulenceModel::Laminar))
        })
        .collect();
    // (the solid cells of the full mesh of a conjugate case have no model)
    let solid: Vec<bool> = mesh
        .zones
        .iter()
        .map(|z| {
            case.regions
                .values()
                .any(|r| r.kind == RegionKind::Solid && r.zones.contains(z))
        })
        .collect();
    let at = |v: &[bool], c: usize| v[mesh.cell_zone[c] as usize];
    for f in 0..mesh.n_interior_faces() {
        let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
        if at(&zone, o) != at(&zone, n) && !at(&solid, o) && !at(&solid, n) {
            return Err(model_error(format!(
                "a laminar fluid region shares faces with a turbulent one (one at {:?}): the \
                 model is that of a whole fluid part; set turbulence = \"laminar\" on every \
                 region of the part, or on none",
                face_centroid(mesh, f)
            )));
        }
    }
    Ok(Some((0..mesh.n_cells).map(|c| at(&zone, c)).collect()))
}

/// The Pr_t of every fluid region that sets one of its own (stage MF-C):
/// per cell zone of `mesh`, `None` where no region does.
pub fn zone_turbulent_prandtl(case: &FlowCase, mesh: &Mesh) -> Option<Vec<Option<f64>>> {
    let v: Vec<Option<f64>> = mesh
        .zones
        .iter()
        .map(|z| {
            case.regions
                .values()
                .find(|r| r.zones.contains(z))
                .and_then(|r| r.turbulent_prandtl)
        })
        .collect();
    (!case.turbulence.is_laminar() && v.iter().any(Option::is_some)).then_some(v)
}

fn model_error(message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::REG_MODEL, message).key("regions"))
}

/// The models of the fluid regions (D194, MF1; REG011).
fn validate_models(case: &FlowCase) -> Result<()> {
    let own = case.turbulence.model;
    for (name, r) in &case.regions {
        let at = format!("[regions.{name}]");
        if r.kind != RegionKind::Fluid && (r.turbulence.is_some() || r.turbulent_prandtl.is_some())
        {
            return Err(model_error(format!(
                "{at} turbulence and turbulent_prandtl are models of a fluid region"
            )));
        }
        if let Some(m) = r.turbulence
            && m != TurbulenceModel::Laminar
            && m != own
        {
            return Err(model_error(format!(
                "{at} turbulence = \"{}\": a region is laminar or takes the model of \
                 [turbulence] ({}); one run solves one turbulence model. Set [turbulence] model \
                 = \"{}\" and turbulence = \"laminar\" on the laminar regions",
                m.name(),
                own.name(),
                m.name()
            )));
        }
        if let Some(p) = r.turbulent_prandtl {
            if !(p > 0.0 && p.is_finite()) {
                return Err(model_error(format!(
                    "{at} turbulent_prandtl must be > 0, is {p}"
                )));
            }
            let Some(e) = &case.energy else {
                return Err(model_error(format!(
                    "{at} turbulent_prandtl needs the energy equation ([energy])"
                )));
            };
            if e.turbulent_prandtl_model != crate::scalar::PrandtlModel::Constant {
                return Err(model_error(format!(
                    "{at} turbulent_prandtl belongs to the constant model of Pr_t; the case \
                     sets another [energy] turbulent_prandtl_model"
                )));
            }
        }
        if let Some(b) = &r.buoyancy {
            let model = case.buoyancy.model;
            let bad = |x: Option<f64>| x.is_some_and(|x| !(x.is_finite() && x > 0.0));
            let wrong = if r.kind != RegionKind::Fluid {
                Some("buoyancy is a model of a fluid region")
            } else if model == crate::buoyancy::Model::None {
                Some("buoyancy needs a [buoyancy] model of the case")
            } else if b
                .model
                .is_some_and(|m| m != model && m != crate::buoyancy::Model::None)
            {
                Some("buoyancy.model is \"none\" or the model of [buoyancy]")
            } else if crate::phase::any(case) {
                Some("buoyancy: the parts of a heat pipe take their own reference densities")
            } else if bad(b.reference_temperature) || bad(b.reference_density) {
                Some("buoyancy: reference_temperature and reference_density must be > 0")
            } else if b.expansion_coefficient.is_some_and(|x| !x.is_finite()) {
                Some("buoyancy.expansion_coefficient must be finite")
            } else {
                None
            };
            if let Some(w) = wrong {
                return Err(model_error(format!("{at} {w}")));
            }
        }
        if r.turbulence == Some(TurbulenceModel::Laminar)
            && own != TurbulenceModel::Laminar
            && let Some(i) = &r.initial
            && (i.k.is_some() || i.omega.is_some() || i.epsilon.is_some())
        {
            return Err(model_error(format!(
                "{at} is laminar and takes no start values of the turbulence \
                 ([regions.{name}.initial] k, omega, epsilon)"
            )));
        }
    }
    let laminar = has_laminar_region(case);
    let prt = case.regions.values().any(|r| r.turbulent_prandtl.is_some());
    let what = if (laminar || prt) && case.les.is_some() {
        Some("large-eddy simulation ([les])")
    } else if laminar && (!case.mrf.is_empty() || !case.sliding.is_empty()) {
        Some("a rotating zone ([[mrf]] or [[sliding]])")
    } else {
        None
    };
    match what {
        Some(w) => Err(model_error(format!(
            "models per fluid region (turbulence, turbulent_prandtl) do not yet work with {w}"
        ))),
        None => Ok(()),
    }
}

/// The settings that do not yet work with several fluids (REG006).
pub fn validate(case: &FlowCase) -> Result<()> {
    validate_models(case)?;
    if !several(case) {
        return Ok(());
    }
    let phase = crate::phase::any(case);
    let closed = case.energy.as_ref().is_some_and(|e| {
        e.thermodynamic_pressure == crate::density::ThermodynamicPressure::ClosedVolume
    });
    let what = if crate::density::wanted(case) && closed && phase {
        Some(
            "a closed volume of a variable density in a heat pipe (its vapour takes the \
             saturation pressure of the phase-change interface)",
        )
    } else if case.gravity.is_some()
        && phase
        && case.buoyancy.model == crate::buoyancy::Model::Boussinesq
    {
        Some("the Boussinesq model in a heat pipe; use model = \"variable-density\" or none")
    } else if case.gravity.is_some()
        && case
            .boundary
            .values()
            .any(|b| b.pressure_kind() == Some(crate::buoyancy::PressureKind::Static))
    {
        Some(
            "pressure_kind = \"static\" with gravity: every fluid has its own reference density; \
             give the reduced pressure (the default, an ambient at rest)",
        )
    } else if !case.mrf.is_empty() || !case.sliding.is_empty() {
        Some("a rotating zone ([[mrf]] or [[sliding]])")
    } else if case.flow.frame_rotation != [0.0; 3] {
        Some("a rotating frame (flow.frame_rotation)")
    } else if !case.scalars.is_empty() {
        Some("passive scalars")
    } else if case.boundary.values().any(|b| b.is_convective_outlet()) {
        Some("a convective outlet")
    } else {
        None
    };
    match what {
        Some(w) => Err(diag::err(
            Diagnostic::new(
                diag::REG_FLUIDS_UNSUPPORTED,
                format!(
                    "several fluids in one case (fluid regions with a material or temperature of \
                     their own) do not yet work with {w}"
                ),
            )
            .key("regions"),
        )),
        None => Ok(()),
    }
}

/// The reference density of every cell of the flow of a case of several
/// fluids with gravity (stage HP6): the volume mean of the density of the
/// cell's fluid at the time of the call (the start), one number per fluid.
/// The reduced pressure of each fluid is then p′ = p − ρ_ref g·(x − x_ref)
/// with its own ρ_ref, so that a fluid at rest at its own density needs no
/// pressure gradient, and the body force of a cell is (ρ − ρ_ref) g with
/// the reference of its fluid. `None` with one fluid or outside a
/// conjugate case.
pub(crate) fn part_reference_densities(fl: &crate::simplec::Flow) -> Option<Vec<f64>> {
    let view = fl.cht.as_deref()?.view.clone();
    let full = &view.full_case;
    if !several(full) {
        return None;
    }
    // the fluid of a flow cell: the region of its zone when that region has
    // a fluid of its own, else the `[fluid]` (porous regions of the liquid
    // included)
    let zone_fluid: Vec<usize> = view
        .mesh
        .zones
        .iter()
        .map(|z| {
            full.regions
                .iter()
                .enumerate()
                .find(|(_, (n, r))| r.zones.contains(z) && crate::energy::own_fluid(full, n))
                .map_or(0, |(i, _)| i + 1)
        })
        .collect();
    let n = fl.disc.n_cells;
    let of: Vec<usize> = (0..n)
        .map(|c| zone_fluid[view.mesh.cell_zone[view.cell[c] as usize] as usize])
        .collect();
    let k = full.regions.len() + 1;
    let (mut mass, mut vol) = (vec![Vec::new(); k], vec![Vec::new(); k]);
    for c in 0..n {
        let v = fl.disc.cell_volume[c];
        mass[of[c]].push(fl.phys.rho_at(c) * v);
        vol[of[c]].push(v);
    }
    let rho: Vec<f64> = (0..k)
        .map(|i| {
            let v: f64 = vol[i].iter().exact_sum();
            if v > 0.0 {
                mass[i].iter().exact_sum() / v
            } else {
                0.0
            }
        })
        .collect();
    Some(of.iter().map(|&i| rho[i]).collect())
}

/// One fluid part, for the log and the report.
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct PartInfo {
    /// Number of cells.
    pub cells: usize,
    /// The regions (`fluid`: cells outside the regions).
    pub regions: Vec<String>,
    /// The fluids (material at its temperature).
    pub fluids: Vec<String>,
    /// The turbulence model of the part (`laminar` in a laminar region).
    pub turbulence: String,
    /// The boundaries that touch the part.
    pub boundaries: Vec<String>,
    /// A boundary of the part fixes the pressure level.
    pub pressure: bool,
    /// No boundary of the part lets fluid in or out: its pressure level is
    /// that of a reference cell.
    pub closed: bool,
}

/// The fluid parts of the flow mesh `mesh` of `case` (the fluid view of a
/// conjugate case): REG004 when two fluids share a face, REG003 when a
/// part of several has an inlet or an outlet but no pressure boundary. A
/// closed part takes a reference cell of its own in the flow solver.
pub fn check(case: &FlowCase, mesh: &Mesh) -> Result<Vec<PartInfo>> {
    let (of_zone, labels) = zone_fluids(case, mesh);
    let fluid_of = |c: usize| of_zone[mesh.cell_zone[c] as usize];
    let region_of_zone: Vec<String> = mesh
        .zones
        .iter()
        .map(|z| {
            case.regions
                .iter()
                .find(|(_, r)| r.kind == RegionKind::Fluid && r.zones.contains(z))
                .map_or_else(|| "fluid".to_string(), |(n, _)| n.clone())
        })
        .collect();
    // one fluid: nothing to check without solids (the parts of a single
    // fluid, such as a rotor behind a sliding interface, are joined by their
    // interfaces)
    let p = parts(mesh);
    if labels.len() <= 1
        && (case.fluid_view.is_none()
            || p.n < 2
            || !case.sliding.is_empty()
            || !case.mrf.is_empty())
    {
        return Ok(Vec::new());
    }
    let (laws, law_of) = crate::buoyancy::laws(case, &mesh.zones)?;
    for f in 0..mesh.n_interior_faces() {
        let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
        let (a, b) = (fluid_of(o), fluid_of(n));
        if !laws.is_empty() && a == b {
            let law = |c: usize| laws[law_of[mesh.cell_zone[c] as usize] as usize].constants;
            let (x, y) = (law(o), law(n));
            if (x.rho_ref, x.g) != (y.rho_ref, y.g) {
                return Err(model_error(format!(
                    "two regions of one fluid part have different buoyancy (reference density \
                     {} and {} kg/m³) and share faces (one at {:?}): the reduced pressure of a \
                     part has one reference",
                    x.rho_ref,
                    y.rho_ref,
                    face_centroid(mesh, f)
                )));
            }
        }
        if a != b {
            let ro = &region_of_zone[mesh.cell_zone[o] as usize];
            let rn = &region_of_zone[mesh.cell_zone[n] as usize];
            return Err(diag::err(
                Diagnostic::new(
                    diag::REG_FLUIDS_TOUCH,
                    format!(
                        "region `{ro}` ({}) and region `{rn}` ({}) share faces (one at {:?}): \
                         two different fluids may meet only through a solid region or a thin \
                         wall ([interfaces.<name>] thin_wall); a direct contact is a two-phase \
                         interface (multiphase, L3)",
                        labels[a as usize],
                        labels[b as usize],
                        face_centroid(mesh, f)
                    ),
                )
                .key(format!("regions.{}", if ro == "fluid" { rn } else { ro })),
            ));
        }
    }
    let laminar = laminar_cells(case, mesh)?;
    let mut out: Vec<PartInfo> = (0..p.n)
        .map(|_| PartInfo {
            cells: 0,
            regions: Vec::new(),
            fluids: Vec::new(),
            turbulence: case.turbulence.model.name().to_string(),
            boundaries: Vec::new(),
            pressure: false,
            closed: true,
        })
        .collect();
    for c in 0..mesh.n_cells {
        let i = &mut out[p.part[c] as usize];
        i.cells += 1;
        if laminar.as_ref().is_some_and(|l| l[c]) {
            i.turbulence = TurbulenceModel::Laminar.name().to_string();
        }
        let r = &region_of_zone[mesh.cell_zone[c] as usize];
        if !i.regions.contains(r) {
            i.regions.push(r.clone());
        }
        let l = &labels[fluid_of(c) as usize];
        if !i.fluids.contains(l) {
            i.fluids.push(l.clone());
        }
    }
    for b in &mesh.boundaries {
        let pressure = case
            .boundary
            .get(&b.name)
            .is_some_and(BoundaryCondition::is_pressure);
        let open = (case.boundary.get(&b.name)).is_some_and(BoundaryCondition::is_open);
        let mut seen = vec![false; p.n];
        for f in b.range() {
            seen[p.part[mesh.owner[f] as usize] as usize] = true;
        }
        for (k, s) in seen.iter().enumerate() {
            if *s {
                out[k].boundaries.push(b.name.clone());
                out[k].pressure |= pressure;
                out[k].closed &= !open;
            }
        }
    }
    for i in &mut out {
        i.regions.sort();
        i.fluids.sort();
    }
    if p.n > 1
        && let Some((k, i)) = (out.iter().enumerate()).find(|(_, i)| !i.pressure && !i.closed)
    {
        return Err(diag::err(
            Diagnostic::new(
                diag::REG_PART_REFERENCE,
                format!(
                    "fluid part {} of {} (regions {}, {} cells, boundaries {}) has an inlet or an \
                     outlet but no pressure boundary: in a case of several fluid parts each open \
                     part needs one (a pressure outlet or inlet) to fix its pressure level",
                    k + 1,
                    p.n,
                    i.regions.join(", "),
                    i.cells,
                    if i.boundaries.is_empty() {
                        "none".to_string()
                    } else {
                        i.boundaries.join(", ")
                    }
                ),
            )
            .key("boundary"),
        ));
    }
    Ok(out)
}

pub(crate) fn face_centroid(mesh: &Mesh, f: usize) -> [f64; 3] {
    let nodes = mesh.face(f);
    let mut x = [0.0; 3];
    for &v in nodes {
        for (d, xd) in x.iter_mut().enumerate() {
            *xd += mesh.points[v as usize][d];
        }
    }
    x.map(|v| v / nodes.len().max(1) as f64)
}

/// The REG005 note: one line per part, when the case has more than one
/// fluid or part.
pub fn notes(parts: &[PartInfo]) -> Vec<String> {
    let fluids: std::collections::BTreeSet<&String> =
        parts.iter().flat_map(|p| p.fluids.iter()).collect();
    if parts.len() < 2 && fluids.len() < 2 {
        return Vec::new();
    }
    let mut v = vec![format!(
        "[REG005] {} fluid part(s), {} fluid(s)",
        parts.len(),
        fluids.len()
    )];
    for (k, p) in parts.iter().enumerate() {
        v.push(format!(
            "[REG005]   part {}: {} cells, regions {}, fluid {}, {}, {}boundaries {}",
            k + 1,
            p.cells,
            p.regions.join(", "),
            p.fluids.join(", "),
            p.turbulence,
            if p.closed {
                "closed (pressure level of a reference cell), "
            } else {
                ""
            },
            p.boundaries.join(", ")
        ));
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_strip_is_one_part() {
        // one strip of four cells: one part
        let src = r#"
[mesh.generate]
type = "hex"
dimension = 2
upper = [4.0, 1.0, 1.0]
cells = [4, 1, 1]
"#;
        let case: FlowCase = toml::from_str(src).unwrap();
        let (mesh, _, _) = crate::case::mesh_for(&case, None).unwrap();
        let p = parts(&mesh);
        assert_eq!(p.n, 1);
        assert!(p.part.iter().all(|&x| x == 0));
    }
}
