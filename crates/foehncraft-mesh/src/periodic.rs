//! Periodic boundary pairs (D29, D109 (1)): translated and turned.
//!
//! [`pair`] matches the faces of two boundaries that are translated copies
//! of each other, x_b = x_a + T, or turned copies about an axis (the sides
//! of a sector, x_b = R (x_a − x₀) + x₀, [`Rotation`]), and turns them into
//! the periodic faces of
//! [`crate::mesh::Periodic`]: each side keeps its own face, owned by its
//! cell, with the cell of the partner face as neighbour and the shift ∓T
//! that places that cell next to the face. The faces are matched by their
//! centroids (moved by T) and checked by their area vectors (opposite), so
//! the two boundaries must carry conformal copies of the same face set, as
//! a periodic mesh from the built-in generator or from Gmsh's
//! `Periodic Surface` has.
//!
//! The translation is the difference of the area-weighted centroids of the
//! two boundaries unless the case gives it; a turn is always given. On a
//! turned pair the shift moves the neighbour's centroid to its turned place
//! (so it differs from face to face), and [`crate::mesh::Periodic::turn`]
//! holds the matrix that turns a vector of the neighbour cell (a velocity,
//! a gradient) into the frame of the face. Pairing is the last step of the
//! mesh set-up, after renumbering, on a single partition.

use crate::geometry::{add, dot, norm, polygon_area_centroid, sub};
use crate::mesh::{Boundary, Mesh, Periodic, PeriodicPair};
use std::collections::HashMap;

/// The identity matrix (the turn of a face of a translated pair).
pub const IDENTITY: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// One requested pair.
#[derive(Debug, Clone, PartialEq)]
pub struct PairSpec {
    /// First boundary.
    pub a: String,
    /// Partner boundary.
    pub b: String,
    /// Translation from `a` to `b` (m); `None`: from the face centroids
    /// (unless `rotation` is given).
    pub translation: Option<[f64; 3]>,
    /// Turn from `a` to `b`; excludes `translation`.
    pub rotation: Option<Rotation>,
}

/// A turn about an axis: x ↦ R (x − origin) + origin, right-handed about
/// `axis` by `angle_deg`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rotation {
    /// A point on the axis (m).
    pub origin: [f64; 3],
    /// Unit direction of the axis.
    pub axis: [f64; 3],
    /// Angle (degrees), right-handed about `axis`.
    pub angle_deg: f64,
}

impl Rotation {
    /// The turn by `angle_deg` about the axis through `origin` along `axis`
    /// (any length); an error for a zero or non-finite axis, a non-finite
    /// origin or an angle that is not a turn (0 or a whole number of
    /// revolutions).
    pub fn new(origin: [f64; 3], axis: [f64; 3], angle_deg: f64) -> Result<Self, String> {
        let l = norm(axis);
        if !(l > 0.0 && l.is_finite()) {
            return Err(format!("the rotation axis {axis:?} has no direction"));
        }
        if origin.iter().any(|v| !v.is_finite()) {
            return Err(format!("the rotation origin {origin:?} is not finite"));
        }
        let rest = angle_deg.rem_euclid(360.0);
        if !angle_deg.is_finite() || rest.min(360.0 - rest) < 1e-9 {
            return Err(format!(
                "the rotation angle {angle_deg}° is not a turn (it must not be 0 or a whole \
                 number of revolutions)"
            ));
        }
        Ok(Self {
            origin,
            axis: axis.map(|v| v / l),
            angle_deg,
        })
    }

    /// The rotation matrix R (Rodrigues' formula), rows first.
    pub fn matrix(&self) -> [[f64; 3]; 3] {
        let (s, c) = self.angle_deg.to_radians().sin_cos();
        let [x, y, z] = self.axis;
        let t = 1.0 - c;
        [
            [c + x * x * t, x * y * t - z * s, x * z * t + y * s],
            [y * x * t + z * s, c + y * y * t, y * z * t - x * s],
            [z * x * t - y * s, z * y * t + x * s, c + z * z * t],
        ]
    }

    /// The point `x` turned.
    pub fn apply(&self, x: [f64; 3]) -> [f64; 3] {
        add(turn(&self.matrix(), sub(x, self.origin)), self.origin)
    }

    /// The opposite turn.
    pub fn inverse(&self) -> Self {
        Self {
            angle_deg: -self.angle_deg,
            ..*self
        }
    }
}

/// The vector `v` turned by the matrix `r`, r v.
pub fn turn(r: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [dot(r[0], v), dot(r[1], v), dot(r[2], v)]
}

/// The transpose of `r` (the inverse of a rotation matrix).
pub fn transpose(r: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    [
        [r[0][0], r[1][0], r[2][0]],
        [r[0][1], r[1][1], r[2][1]],
        [r[0][2], r[1][2], r[2][2]],
    ]
}

/// Relative tolerance of the face matching (to the face size √|S|).
pub const MATCH_TOLERANCE: f64 = 1e-6;

struct Side {
    faces: Vec<usize>,
    centroid: Vec<[f64; 3]>,
    area: Vec<[f64; 3]>,
}

fn side(mesh: &Mesh, b: &Boundary) -> Side {
    let faces: Vec<usize> = b.range().collect();
    let (mut area, mut centroid) = (Vec::new(), Vec::new());
    for &f in &faces {
        let (s, c) = polygon_area_centroid(&mesh.points, mesh.face(f));
        area.push(s);
        centroid.push(c);
    }
    Side {
        faces,
        centroid,
        area,
    }
}

fn mean_centroid(s: &Side) -> [f64; 3] {
    let mut c = [0.0; 3];
    let mut w = 0.0;
    for (x, a) in s.centroid.iter().zip(&s.area) {
        let m = norm(*a);
        for d in 0..3 {
            c[d] += m * x[d];
        }
        w += m;
    }
    c.map(|v| v / w)
}

/// The mesh with the faces of the requested pairs made periodic.
pub fn pair(mesh: &Mesh, specs: &[PairSpec]) -> Result<Mesh, String> {
    pair_with_order(mesh, specs).map(|(m, _)| m)
}

/// [`pair`], with the face of `mesh` behind each face of the new mesh.
pub fn pair_with_order(mesh: &Mesh, specs: &[PairSpec]) -> Result<(Mesh, Vec<usize>), String> {
    if specs.is_empty() {
        return Ok((mesh.clone(), (0..mesh.n_faces()).collect()));
    }
    if mesh.periodic.is_some() {
        return Err("the mesh is paired already".into());
    }
    if mesh.n_halo != 0 || mesh.n_inner_faces != mesh.n_interior_faces() {
        return Err("periodic pairs need the whole mesh on one partition".into());
    }
    let ni = mesh.n_interior_faces();
    let mut used: Vec<&str> = Vec::new();
    let mut matched: Vec<(Vec<usize>, Vec<usize>, [f64; 3])> = Vec::new();
    for sp in specs {
        for n in [&sp.a, &sp.b] {
            if used.contains(&n.as_str()) {
                return Err(format!("boundary `{n}` is in more than one periodic pair"));
            }
            used.push(n);
        }
        if sp.a == sp.b {
            return Err(format!(
                "boundary `{}` cannot be its own periodic partner",
                sp.a
            ));
        }
        let ba = mesh
            .boundary(&sp.a)
            .ok_or_else(|| format!("no boundary `{}` for the periodic pair", sp.a))?;
        let bb = mesh
            .boundary(&sp.b)
            .ok_or_else(|| format!("no boundary `{}` for the periodic pair", sp.b))?;
        let (sa, sb) = (side(mesh, ba), side(mesh, bb));
        if sa.faces.len() != sb.faces.len() {
            return Err(format!(
                "periodic pair `{}`–`{}`: {} and {} faces; the two boundaries must carry \
                 conformal copies of the same faces",
                sp.a,
                sp.b,
                sa.faces.len(),
                sb.faces.len()
            ));
        }
        if sa.faces.is_empty() {
            return Err(format!("periodic pair `{}`–`{}` has no faces", sp.a, sp.b));
        }
        if sp.translation.is_some() && sp.rotation.is_some() {
            return Err(format!(
                "periodic pair `{}`–`{}`: give a translation or a rotation, not both",
                sp.a, sp.b
            ));
        }
        let t = match (sp.translation, sp.rotation) {
            (Some(t), _) => t,
            (None, None) => sub(mean_centroid(&sb), mean_centroid(&sa)),
            (None, Some(_)) => [0.0; 3],
        };
        let rot = sp.rotation.map(|r| (r, r.matrix()));
        // side a moved onto side b
        let moved = |x: [f64; 3]| match &rot {
            Some((r, _)) => r.apply(x),
            None => add(x, t),
        };
        let moved_area = |s: [f64; 3]| match &rot {
            Some((_, m)) => turn(m, s),
            None => s,
        };
        // a hash grid on the centroids of side b, cell size the smallest
        // face size
        let h = sb
            .area
            .iter()
            .map(|a| norm(*a).sqrt())
            .fold(f64::INFINITY, f64::min);
        if h <= 0.0 || !h.is_finite() {
            return Err(format!(
                "periodic pair `{}`–`{}`: degenerate faces",
                sp.a, sp.b
            ));
        }
        let key = |x: [f64; 3]| x.map(|v| (v / h).floor() as i64);
        let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for (i, &x) in sb.centroid.iter().enumerate() {
            grid.entry(key(x)).or_default().push(i);
        }
        let mut taken = vec![false; sb.faces.len()];
        let mut bmatch = Vec::with_capacity(sa.faces.len());
        for i in 0..sa.faces.len() {
            let x = moved(sa.centroid[i]);
            let k = key(x);
            let size = norm(sa.area[i]).sqrt();
            let mut best: Option<(f64, usize)> = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(v) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                            for &j in v {
                                let e = norm(sub(sb.centroid[j], x));
                                if best.is_none_or(|b| e < b.0) {
                                    best = Some((e, j));
                                }
                            }
                        }
                    }
                }
            }
            let Some((e, j)) = best.filter(|b| b.0 <= MATCH_TOLERANCE * size) else {
                let how = match &sp.rotation {
                    Some(r) => format!(
                        "turned by {}° about the axis {:?} through {:?}; the faces must be \
                         conformal turned copies",
                        r.angle_deg, r.axis, r.origin
                    ),
                    None => {
                        format!("translation {t:?}; the faces must be conformal translated copies")
                    }
                };
                return Err(format!(
                    "periodic pair `{}`–`{}`: face {} at {:?} has no partner at {:?} ({how})",
                    sp.a, sp.b, sa.faces[i], sa.centroid[i], x
                ));
            };
            let _ = e;
            if taken[j] {
                return Err(format!(
                    "periodic pair `{}`–`{}`: two faces meet the same partner",
                    sp.a, sp.b
                ));
            }
            let (s1, s2) = (moved_area(sa.area[i]), sb.area[j]);
            if norm(add(s1, s2)) > 1e-6 * norm(s1) {
                return Err(format!(
                    "periodic pair `{}`–`{}`: faces {} and {} differ in area or orientation",
                    sp.a, sp.b, sa.faces[i], sb.faces[j]
                ));
            }
            taken[j] = true;
            bmatch.push(sb.faces[j]);
        }
        if rot.is_none() && dot(t, t) == 0.0 {
            return Err(format!(
                "periodic pair `{}`–`{}`: zero translation",
                sp.a, sp.b
            ));
        }
        matched.push((sa.faces, bmatch, t));
    }

    // the new face order: inner faces, the periodic faces pair by pair
    // (side a, then side b in the order of their partners), the other
    // boundaries
    let mut order: Vec<usize> = (0..ni).collect();
    let mut pairs = Vec::new();
    let mut shift = Vec::new();
    let mut turns = Vec::new();
    let mut pair_of = Vec::new();
    let mut partner = Vec::new();
    // cell centroids for the shifts of turned pairs
    let centroids = specs
        .iter()
        .any(|s| s.rotation.is_some())
        .then(|| crate::Geometry::compute(mesh).cell_centroid);
    for (k, ((af, bf, t), sp)) in matched.iter().zip(specs).enumerate() {
        let a0 = order.len();
        order.extend(af);
        let b0 = order.len();
        order.extend(bf);
        let n = af.len();
        match (&sp.rotation, &centroids) {
            (Some(r), Some(xc)) => {
                // a face of side a sees its neighbour (on side b) turned
                // back, a face of side b its neighbour turned forward
                let (back, fwd) = (r.inverse(), *r);
                let (mb, mf) = (back.matrix(), fwd.matrix());
                for &(faces, rr, m) in &[(bf, &back, mb), (af, &fwd, mf)] {
                    for &q in faces.iter() {
                        let x = xc[mesh.owner[q] as usize];
                        shift.push(sub(rr.apply(x), x));
                        turns.push(m);
                    }
                }
            }
            _ => {
                shift.extend(std::iter::repeat_n(t.map(|v| -v), n));
                shift.extend(std::iter::repeat_n(*t, n));
                turns.extend(std::iter::repeat_n(IDENTITY, 2 * n));
            }
        }
        for i in 0..n {
            pair_of.push(k as u32);
            partner.push((b0 + i) as u32);
        }
        for i in 0..n {
            pair_of.push(k as u32);
            partner.push((a0 + i) as u32);
        }
        pairs.push(PeriodicPair {
            a: sp.a.clone(),
            b: sp.b.clone(),
            translation: *t,
            rotation: sp.rotation,
            a_faces: a0..b0,
            b_faces: b0..b0 + n,
        });
    }
    if centroids.is_none() {
        turns.clear();
    }
    let n_interior = order.len();
    let mut boundaries = Vec::new();
    for b in &mesh.boundaries {
        if used.contains(&b.name.as_str()) {
            continue;
        }
        let start = order.len();
        order.extend(b.range());
        boundaries.push(Boundary {
            name: b.name.clone(),
            start,
            len: b.len,
        });
    }
    debug_assert_eq!(order.len(), mesh.n_faces());

    let mut m = Mesh {
        points: mesh.points.clone(),
        n_inner_faces: ni,
        n_cells: mesh.n_cells,
        n_inner_cells: mesh.n_inner_cells,
        n_halo: 0,
        boundaries,
        cell_zone: mesh.cell_zone.clone(),
        zones: mesh.zones.clone(),
        cell_id: mesh.cell_id.clone(),
        point_id: mesh.point_id.clone(),
        ..Default::default()
    };
    m.face_ptr.push(0);
    for &f in &order {
        m.face_nodes.extend_from_slice(mesh.face(f));
        m.face_ptr.push(m.face_nodes.len() as u32);
        m.owner.push(mesh.owner[f]);
        m.face_id.push(mesh.face_id[f]);
    }
    m.neighbour = mesh.neighbour[..ni].to_vec();
    for i in 0..n_interior - ni {
        let q = partner[i] as usize;
        let n = m.owner[q];
        if n == m.owner[ni + i] && turns.is_empty() {
            let pr = &pairs[pair_of[i] as usize];
            return Err(format!(
                "periodic pair `{}`–`{}`: a cell touches both sides; the mesh needs at least \
                 two cells across the periodic direction",
                pr.a, pr.b
            ));
        }
        m.neighbour.push(n);
    }
    m.periodic = Some(Periodic {
        pairs,
        start: ni,
        shift,
        turn: turns,
        partner,
        pair: pair_of,
    });
    m.build_cell_faces();
    m.validate()?;
    Ok((m, order))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Geometry;
    use crate::generate::{BoxSpec, Kind};

    fn spec(a: &str, b: &str) -> PairSpec {
        PairSpec {
            a: a.into(),
            b: b.into(),
            translation: None,
            rotation: None,
        }
    }

    #[test]
    fn pairs_the_box_in_x_and_z() {
        for (kind, perturb) in [
            (Kind::Hex, 0.0),
            (Kind::Poly, 0.0),
            (Kind::Tet, 0.0),
            (Kind::Hex, 0.2),
            (Kind::Poly, 0.2),
            (Kind::Tet, 0.2),
        ] {
            // perturbed nodes: the generator keeps the periodic sides
            // translated copies
            let spec_box = BoxSpec {
                perturb,
                periodic: [true, false, true],
                ..BoxSpec::new(kind, 3, [4, 3, 5])
            };
            let m = spec_box.generate().unwrap();
            let names: Vec<String> = m.boundaries.iter().map(|b| b.name.clone()).collect();
            assert!(names.contains(&"xmin".to_string()), "{names:?}");
            let p = pair(&m, &[spec("xmin", "xmax"), spec("zmin", "zmax")]).unwrap();
            p.validate().unwrap();
            let pd = p.periodic.as_ref().unwrap();
            assert_eq!(pd.pairs.len(), 2);
            assert!((pd.pairs[0].translation[0] - 1.0).abs() < 1e-12);
            assert!(p.boundary("xmin").is_none() && p.boundary("ymin").is_some());
            // geometry unchanged (to round-off: the faces of a cell are
            // summed in another order)
            let (g0, g1) = (Geometry::compute(&m), Geometry::compute(&p));
            for c in 0..m.n_cells {
                assert!((g0.cell_volume[c] - g1.cell_volume[c]).abs() < 1e-15);
                assert!(norm(sub(g0.cell_centroid[c], g1.cell_centroid[c])) < 1e-14);
            }
            // the shifted neighbour lies on the other side of the face
            for f in pd.start..p.n_interior_faces() {
                let i = f - pd.start;
                let xn = add(g1.cell_centroid[p.neighbour[f] as usize], pd.shift[i]);
                let xp = g1.cell_centroid[p.owner[f] as usize];
                assert!(dot(sub(xn, xp), g1.face_area[f]) > 0.0);
                assert_eq!(pd.partner[pd.partner[i] as usize - pd.start] as usize, f);
            }
        }
    }

    /// A sector of `angle` degrees about the x axis (annulus 0.5 < r < 1,
    /// x in [0, 1]), its side planes `zmin` (at −angle/2) and `zmax`, with
    /// every point moved by the rigid motion x ↦ Q x + c (Q = 1 for
    /// `None`).
    fn sector(angle: f64, q: Option<Rotation>, c: [f64; 3]) -> Mesh {
        let spec = BoxSpec {
            lower: [0.0, 0.5, 0.0],
            upper: [1.0, 1.0, 1.0],
            wedge: Some(angle),
            ..BoxSpec::new(Kind::Hex, 3, [3, 4, 6])
        };
        let mut m = spec.generate().unwrap();
        for p in &mut m.points {
            *p = add(q.map_or(*p, |q| q.apply(*p)), c);
        }
        m
    }

    fn turned(a: &str, b: &str, r: Rotation) -> PairSpec {
        PairSpec {
            rotation: Some(r),
            ..spec(a, b)
        }
    }

    #[test]
    fn pairs_the_sides_of_a_sector() {
        // the sector about x, and the same sector moved to a slanted axis
        // through an off-origin point
        let slant = Rotation::new([0.0; 3], [1.0, 2.0, -0.5], 37.0).unwrap();
        for (angle, q, c) in [
            (45.0, None, [0.0; 3]),
            (45.0, Some(slant), [0.3, -1.2, 2.0]),
            (72.0, Some(slant), [0.0, 0.5, 0.0]),
        ] {
            let m = sector(angle, q, c);
            // the axis x through the origin, moved with the mesh
            let axis = q.map_or([1.0, 0.0, 0.0], |q| turn(&q.matrix(), [1.0, 0.0, 0.0]));
            let origin = c;
            let r = Rotation::new(origin, axis, angle).unwrap();
            let p = pair(&m, &[turned("zmin", "zmax", r)]).unwrap();
            p.validate().unwrap();
            let pd = p.periodic.as_ref().unwrap();
            assert!(pd.is_turned());
            assert_eq!(pd.turn.len(), pd.len());
            assert_eq!(pd.pairs[0].a_faces.len(), 3 * 4);
            let g = Geometry::compute(&p);
            for f in pd.start..p.n_interior_faces() {
                let i = f - pd.start;
                let n = p.neighbour[f] as usize;
                let o = p.owner[f] as usize;
                // the turned neighbour lies across the face, at the place
                // of the partner's owner turned onto this side
                let xn = add(g.cell_centroid[n], pd.shift[i]);
                let xp = g.cell_centroid[o];
                assert!(dot(sub(xn, xp), g.face_area[f]) > 0.0);
                // the turn takes the neighbour's frame to the face's:
                // the area of the partner face turned is minus this face's
                let q = pd.partner[i] as usize;
                let s = turn(&pd.turn[i], g.face_area[q]);
                assert!(norm(add(s, g.face_area[f])) < 1e-12 * norm(s), "{f}");
                // the turned vector of the neighbour centroid relative to
                // the axis is the vector to the shifted centroid
                let rel = turn(&pd.turn[i], sub(g.cell_centroid[n], origin));
                assert!(norm(sub(add(rel, origin), xn)) < 1e-12);
            }
            // the opposite turn on the other side pairs as well, and the
            // wrong sense does not
            let back = pair(&m, &[turned("zmax", "zmin", r.inverse())]).unwrap();
            back.validate().unwrap();
            let e = pair(&m, &[turned("zmin", "zmax", r.inverse())]).unwrap_err();
            assert!(e.contains("turned copies"), "{e}");
        }
    }

    #[test]
    fn a_sector_to_the_axis_pairs_a_cell_with_itself() {
        // one cell across 45 degrees, down to the axis: every cell touches
        // both sides and is its own turned neighbour (the wedge cells at
        // the axis of a blocked sector are)
        let m = BoxSpec {
            lower: [0.0, 0.0, 0.0],
            upper: [1.0, 1.0, 1.0],
            wedge: Some(45.0),
            ..BoxSpec::new(Kind::Hex, 3, [2, 3, 1])
        }
        .generate()
        .unwrap();
        let r = Rotation::new([0.0; 3], [1.0, 0.0, 0.0], 45.0).unwrap();
        let p = pair(&m, &[turned("zmin", "zmax", r)]).unwrap();
        p.validate().unwrap();
        let pd = p.periodic.as_ref().unwrap();
        let g = Geometry::compute(&p);
        let mut own = 0;
        for f in pd.start..p.n_interior_faces() {
            let i = f - pd.start;
            if p.neighbour[f] == p.owner[f] {
                own += 1;
                // the neighbour is the cell itself, turned across the face
                let o = p.owner[f] as usize;
                let xn = add(g.cell_centroid[o], pd.shift[i]);
                assert!(dot(sub(xn, g.cell_centroid[o]), g.face_area[f]) > 0.0);
            }
        }
        assert_eq!(own, pd.len());
    }

    #[test]
    fn a_translated_pair_needs_two_cells_across() {
        let m = BoxSpec {
            periodic: [true, false, false],
            ..BoxSpec::new(Kind::Hex, 3, [1, 2, 2])
        }
        .generate()
        .unwrap();
        let e = pair(&m, &[spec("xmin", "xmax")]).unwrap_err();
        assert!(e.contains("two cells across"), "{e}");
    }

    #[test]
    fn a_translated_pair_has_no_turns() {
        let m = BoxSpec {
            periodic: [true, false, false],
            ..BoxSpec::new(Kind::Hex, 3, [3, 2, 2])
        }
        .generate()
        .unwrap();
        let p = pair(&m, &[spec("xmin", "xmax")]).unwrap();
        let pd = p.periodic.unwrap();
        assert!(pd.turn.is_empty() && !pd.is_turned());
        assert!(pd.pairs[0].rotation.is_none());
    }

    #[test]
    fn refuses_bad_turns() {
        assert!(Rotation::new([0.0; 3], [0.0; 3], 45.0).is_err());
        assert!(Rotation::new([0.0; 3], [0.0, 0.0, 1.0], 0.0).is_err());
        assert!(Rotation::new([0.0; 3], [0.0, 0.0, 1.0], 720.0).is_err());
        assert!(Rotation::new([f64::NAN, 0.0, 0.0], [0.0, 0.0, 1.0], 45.0).is_err());
        let r = Rotation::new([0.0; 3], [1.0, 0.0, 0.0], 45.0).unwrap();
        let m = sector(45.0, None, [0.0; 3]);
        let both = PairSpec {
            translation: Some([1.0, 0.0, 0.0]),
            ..turned("zmin", "zmax", r)
        };
        assert!(pair(&m, &[both]).unwrap_err().contains("not both"));
        // a turn of the wrong angle finds no partners
        let r30 = Rotation::new([0.0; 3], [1.0, 0.0, 0.0], 30.0).unwrap();
        assert!(pair(&m, &[turned("zmin", "zmax", r30)]).is_err());
    }

    #[test]
    fn a_rotation_turns_points_and_vectors() {
        let r = Rotation::new([1.0, 2.0, 0.0], [0.0, 0.0, 2.0], 90.0).unwrap();
        let x = r.apply([2.0, 2.0, 5.0]);
        assert!(norm(sub(x, [1.0, 3.0, 5.0])) < 1e-15);
        let m = r.matrix();
        let t = transpose(&m);
        let v = turn(&t, turn(&m, [0.3, -0.7, 1.1]));
        assert!(norm(sub(v, [0.3, -0.7, 1.1])) < 1e-15);
        assert!(norm(sub(r.inverse().apply(x), [2.0, 2.0, 5.0])) < 1e-15);
    }

    #[test]
    fn refuses_bad_pairs() {
        let m = BoxSpec::new(Kind::Hex, 2, [3, 3, 1]).generate().unwrap();
        assert!(pair(&m, &[spec("xmin", "ymax")]).is_err());
        assert!(pair(&m, &[spec("xmin", "xmin")]).is_err());
        let one = BoxSpec::new(Kind::Hex, 2, [1, 3, 1]).generate().unwrap();
        let e = pair(&one, &[spec("xmin", "xmax")]).unwrap_err();
        assert!(e.contains("two cells"), "{e}");
    }
}
