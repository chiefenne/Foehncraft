//! Mesh quality report.
//!
//! Metrics (all from the geometry of [`crate::geometry`]):
//!
//! - **closure** of a cell: |Σ S_f| / Σ |S_f|, zero up to round-off for a
//!   closed cell (stage-1 acceptance test);
//! - **non-orthogonality** of a face: the angle between its area vector and
//!   the vector d from the owner centroid to the neighbour centroid (for a
//!   boundary face: to the face centroid), in degrees. Boundary faces of one
//!   cell that lie side by side on a smooth wall are pieces of one face and
//!   are judged as that face ([`JoinedBoundary`]);
//! - **skewness** of an interior face: the distance between the face
//!   centroid and the point where the line through both cell centroids
//!   crosses the face plane, divided by |d|;
//! - **face warp**: the largest distance of a face node from the plane
//!   through the face centroid normal to its area vector, divided by the
//!   square root of the face area;
//! - **volume ratio** of an interior face: larger over smaller cell volume;
//! - **aspect ratio** of a cell: the largest over the smallest distance from
//!   the cell centroid to its face centroids (1 for a cube or a regular
//!   tetrahedron);
//! - **inverted** faces: S_f · d ≤ 0, so the neighbour centroid lies behind
//!   the face; and non-positive cell volumes. Both are errors.
//!
//! Two cells that share several faces (the pieces of a bent side of a layer
//! cell or of a merged cut cell) are one face to the discretisation, which
//! takes the sum of their area vectors. Angle, skewness and inversion are
//! those of that face, and it counts once.

use crate::geometry::{Geometry, add, dot, norm, scale, sub};
use crate::mesh::{CellShape, Mesh};
use rayon::prelude::*;
use serde::Serialize;
use std::fmt::Write as _;

/// The largest angle, in degrees, between two boundary faces of one cell
/// that share an edge and are still pieces of one face of a smooth wall.
/// The pieces of a wall face over a curved wall differ by a few degrees; at
/// an edge of the wall the two sides of a cell stand apart by far more.
pub const SMOOTH_WALL_DEG: f64 = 30.0;

/// The non-orthogonality of the boundary faces, with the pieces of one face
/// joined.
///
/// A mesher that keeps a curved wall exact writes the wall face of a cell
/// as several small faces round the wall point in its middle (a polyhedral
/// wall-layer cell has about twelve triangles there). Each piece alone
/// stands far beside the cell centre, and in a thin cell the line from the
/// centre to its centroid is nearly parallel to the wall: counted piece by
/// piece, almost every wall face of such a mesh is above 70°, although the
/// cell sits squarely on its wall. The fluxes of the pieces add up to those
/// of one face (their corrections along the wall cancel), so the angle that
/// says something is that of the joined face: the summed area vector
/// against the line from the cell centre to the area-weighted centroid of
/// the pieces.
///
/// Joined are boundary faces of one cell on one boundary that hang together
/// over shared edges across which their normals differ by at most
/// [`SMOOTH_WALL_DEG`]. A face that stands alone keeps its own angle.
#[derive(Debug, Clone, Default)]
pub struct JoinedBoundary {
    /// Per boundary face (index `f - n_interior_faces`): the
    /// non-orthogonality of the face it is a piece of, in degrees.
    pub non_orthogonality: Vec<f64>,
    /// Per boundary face: whether it is the first piece of its face (`true`
    /// for a face that stands alone), so that a count takes a joined face
    /// once.
    pub first: Vec<bool>,
    /// Number of boundary faces that are a piece of a joined face.
    pub pieces: usize,
    /// Per boundary face: see [`JoinedBoundary::distance`]; 0 where the
    /// face keeps its own distance.
    distance: Vec<f64>,
}

/// Pieces whose distance from the cell centre is that of their joined face
/// within this share lie in one plane: they keep their own to the last bit.
const FLAT_PIECES: f64 = 1e-6;

impl JoinedBoundary {
    /// Joins the boundary faces of `mesh`.
    pub fn of(mesh: &Mesh, geo: &Geometry) -> Self {
        let ni = mesh.n_interior_faces();
        let nf = mesh.n_faces();
        let angle = |s: [f64; 3], x: [f64; 3], p: usize| {
            let d = sub(x, geo.cell_centroid[p]);
            (dot(s, d) / (norm(s) * norm(d)))
                .clamp(-1.0, 1.0)
                .acos()
                .to_degrees()
        };
        let mut out = Self {
            non_orthogonality: (ni..nf)
                .map(|f| {
                    angle(
                        geo.face_area[f],
                        geo.face_centroid[f],
                        mesh.owner[f] as usize,
                    )
                })
                .collect(),
            first: vec![true; nf - ni],
            pieces: 0,
            distance: vec![0.0; nf - ni],
        };
        let smooth = SMOOTH_WALL_DEG.to_radians().cos();
        for patch in &mesh.boundaries {
            let mut faces: Vec<usize> = patch.range().filter(|&f| f >= ni && f < nf).collect();
            faces.sort_unstable_by_key(|&f| (mesh.owner[f], f));
            let mut a = 0;
            while a < faces.len() {
                let p = mesh.owner[faces[a]];
                let mut e = a + 1;
                while e < faces.len() && mesh.owner[faces[e]] == p {
                    e += 1;
                }
                if e - a > 1 {
                    let run = &faces[a..e];
                    for set in smooth_sets(mesh, geo, run, smooth) {
                        let mut s = [0.0; 3];
                        let mut x = [0.0; 3];
                        let mut area = 0.0;
                        for &i in &set {
                            let f = run[i];
                            let w = norm(geo.face_area[f]);
                            s = add(s, geo.face_area[f]);
                            x = add(x, scale(geo.face_centroid[f], w));
                            area += w;
                        }
                        // pieces that fold onto each other are no face
                        if area <= 0.0 || norm(s) <= 0.0 {
                            continue;
                        }
                        let x = scale(x, 1.0 / area);
                        let joined = angle(s, x, p as usize);
                        if !joined.is_finite() {
                            continue;
                        }
                        out.pieces += set.len();
                        let xc = geo.cell_centroid[p as usize];
                        let away = |s: [f64; 3], x: [f64; 3]| dot(s, sub(x, xc)) / norm(s);
                        let y = away(s, x);
                        let bent = set.iter().any(|&i| {
                            let own = away(geo.face_area[run[i]], geo.face_centroid[run[i]]);
                            (own - y).abs() > FLAT_PIECES * y
                        });
                        if y > 0.0 && bent {
                            for &i in &set {
                                out.distance[run[i] - ni] = y;
                            }
                        }
                        for (k, &i) in set.iter().enumerate() {
                            out.non_orthogonality[run[i] - ni] = joined;
                            out.first[run[i] - ni] = k == 0;
                        }
                    }
                }
                a = e;
            }
        }
        out
    }

    /// The distance y (m) from the cell centre straight onto the joined
    /// face that boundary face `fb` (index `f - n_interior_faces`) is a
    /// piece of, y = **d**·**S**/|**S**| with the summed area vector and
    /// the area-weighted centroid of the pieces; `None` for a face that
    /// stands alone and for pieces in one plane, which have it by
    /// themselves.
    ///
    /// The diffusive flux through a wall piece is A (φ_w − φ_P)/y. The
    /// pieces of a bent face lie at different heights below the cell
    /// centre, by as much as a thin first layer is high, so with a y of
    /// its own one piece takes many times the heat and the friction of its
    /// neighbour, and one the centre lies behind has none at all. The flux
    /// of the cell into the wall is one flux over one distance; the pieces
    /// share it by area.
    pub fn distance(&self, fb: usize) -> Option<f64> {
        self.distance.get(fb).copied().filter(|&y| y > 0.0)
    }
}

/// The faces of `run` that lie behind the centre of `cell`: faces of the
/// cell in one wall, inside the mesh for now, which later become a boundary
/// of it (the interface of two regions). As in [`JoinedBoundary`], the
/// pieces of a bent face count with the distance of the joined face.
pub(crate) fn behind_centre(mesh: &Mesh, geo: &Geometry, cell: usize, run: &[usize]) -> Vec<usize> {
    let xc = geo.cell_centroid[cell];
    // (out of the cell)
    let area = |f: usize| {
        let s = geo.face_area[f];
        if mesh.owner[f] as usize == cell {
            s
        } else {
            scale(s, -1.0)
        }
    };
    let ahead = |s: [f64; 3], x: [f64; 3]| dot(s, sub(x, xc)) > 0.0;
    let mut bad: Vec<bool> = run
        .iter()
        .map(|&f| !ahead(area(f), geo.face_centroid[f]))
        .collect();
    if run.len() > 1 && bad.contains(&true) {
        let unit = |f: usize| scale(area(f), 1.0 / norm(area(f)));
        let smooth = SMOOTH_WALL_DEG.to_radians().cos();
        for set in smooth_sets_of(mesh, &unit, run, smooth) {
            let (mut s, mut x, mut sum) = ([0.0; 3], [0.0; 3], 0.0);
            for &i in &set {
                let w = norm(area(run[i]));
                s = add(s, area(run[i]));
                x = add(x, scale(geo.face_centroid[run[i]], w));
                sum += w;
            }
            if sum > 0.0 && ahead(s, scale(x, 1.0 / sum)) {
                set.iter().for_each(|&i| bad[i] = false);
            }
        }
    }
    run.iter()
        .zip(bad)
        .filter_map(|(&f, b)| b.then_some(f))
        .collect()
}

/// The walls between a fluid and a solid cell that lie behind the centre of
/// one of the two, ascending: each region takes its own distance to their
/// interface, and both must be positive.
pub(crate) fn behind_centres(
    m: &Mesh,
    geo: &Geometry,
    inside: &(dyn Fn(usize) -> bool + Sync),
) -> Vec<usize> {
    let mut wall: Vec<(usize, u32, usize)> = (0..m.n_interior_faces())
        .into_par_iter()
        .filter_map(|f| {
            let (o, n) = (m.owner[f] as usize, m.neighbour[f] as usize);
            (inside(o) != inside(n)).then(|| [(o, m.cell_zone[n], f), (n, m.cell_zone[o], f)])
        })
        .flatten_iter()
        .collect();
    wall.sort_unstable();
    // (the faces of one cell to one region)
    let mut bad: Vec<usize> = wall
        .chunk_by(|a, b| (a.0, a.1) == (b.0, b.1))
        .flat_map(|run| {
            let faces: Vec<usize> = run.iter().map(|r| r.2).collect();
            behind_centre(m, geo, run[0].0, &faces)
        })
        .collect();
    bad.sort_unstable();
    bad.dedup();
    bad
}

/// The faces `run` (boundary faces of one cell on one boundary, ascending)
/// as the sets of two or more that hang together over shared edges across
/// which the normals differ by no more than the angle whose cosine is
/// `smooth`; the members of a set are positions in `run`, ascending.
fn smooth_sets(mesh: &Mesh, geo: &Geometry, run: &[usize], smooth: f64) -> Vec<Vec<usize>> {
    let unit = |f: usize| scale(geo.face_area[f], 1.0 / norm(geo.face_area[f]));
    smooth_sets_of(mesh, &unit, run, smooth)
}

/// [`smooth_sets`] with the unit normals given, all out of the cell.
fn smooth_sets_of(
    mesh: &Mesh,
    unit: &dyn Fn(usize) -> [f64; 3],
    run: &[usize],
    smooth: f64,
) -> Vec<Vec<usize>> {
    let mut set: Vec<usize> = (0..run.len()).collect();
    let root = |set: &[usize], mut i: usize| {
        while set[i] != i {
            i = set[i];
        }
        i
    };
    let mut edge: std::collections::HashMap<(u32, u32), usize> = std::collections::HashMap::new();
    for (i, &f) in run.iter().enumerate() {
        let nodes = mesh.face(f);
        for k in 0..nodes.len() {
            let (u, v) = (nodes[k], nodes[(k + 1) % nodes.len()]);
            let Some(&j) = edge.get(&(u.min(v), u.max(v))) else {
                edge.insert((u.min(v), u.max(v)), i);
                continue;
            };
            let (a, b) = (root(&set, i), root(&set, j));
            // a piece without area has no normal: the test fails for NaN
            if a != b && dot(unit(f), unit(run[j])) >= smooth {
                set[a.max(b)] = a.min(b);
            }
        }
    }
    let mut out: std::collections::BTreeMap<usize, Vec<usize>> = std::collections::BTreeMap::new();
    for i in 0..run.len() {
        out.entry(root(&set, i)).or_default().push(i);
    }
    out.into_values().filter(|s| s.len() > 1).collect()
}

/// Minimum, mean and maximum of a metric, with the item where the maximum
/// (or, for `min_at`, the minimum) occurs.
#[derive(Debug, Clone, Copy, Serialize, Default)]
pub struct Stat {
    /// Smallest value.
    pub min: f64,
    /// Mean value.
    pub mean: f64,
    /// Largest value.
    pub max: f64,
    /// Index of the cell or face with the largest value.
    pub max_at: usize,
    /// Index of the cell or face with the smallest value.
    pub min_at: usize,
}

impl Stat {
    fn of(v: &[f64]) -> Self {
        if v.is_empty() {
            return Self::default();
        }
        let mut s = Self {
            min: f64::INFINITY,
            max: f64::NEG_INFINITY,
            ..Default::default()
        };
        for (i, &x) in v.iter().enumerate() {
            if x > s.max {
                s.max = x;
                s.max_at = i;
            }
            if x < s.min {
                s.min = x;
                s.min_at = i;
            }
        }
        s.mean = foehncraft_core::repro::pairwise_sum(v) / v.len() as f64;
        s
    }
}

/// Per-cell quality fields (for output).
#[derive(Debug, Clone, Default)]
pub struct CellQuality {
    /// |Σ S_f| / Σ |S_f| per cell.
    pub closure: Vec<f64>,
    /// Largest non-orthogonality of the faces of each cell, degrees.
    pub non_orthogonality: Vec<f64>,
    /// Largest skewness of the faces of each cell.
    pub skewness: Vec<f64>,
    /// Aspect ratio.
    pub aspect_ratio: Vec<f64>,
    /// Largest volume ratio to a neighbour.
    pub volume_ratio: Vec<f64>,
}

/// The mesh quality report.
#[derive(Debug, Clone, Serialize)]
pub struct QualityReport {
    /// Number of local cells.
    pub cells: usize,
    /// Number of faces.
    pub faces: usize,
    /// Number of interior faces.
    pub interior_faces: usize,
    /// Number of boundary faces.
    pub boundary_faces: usize,
    /// Number of nodes.
    pub points: usize,
    /// Cell count per shape.
    pub shapes: Vec<(String, usize)>,
    /// Faces per cell.
    pub faces_per_cell: Stat,
    /// Boundaries: name, number of faces, area.
    pub boundaries: Vec<(String, usize, f64)>,
    /// Bounding box.
    pub bounding_box: ([f64; 3], [f64; 3]),
    /// Sum of the cell volumes (pairwise sum, D31).
    pub total_volume: f64,
    /// Volume enclosed by the boundary faces, (1/3) Σ x_f · S_f over boundary
    /// faces; equals `total_volume` for a watertight mesh.
    pub boundary_volume: f64,
    /// Cell volumes.
    pub volume: Stat,
    /// Closure.
    pub closure: Stat,
    /// Non-orthogonality, degrees, over all faces; a boundary face that is
    /// a piece of a joined face carries the angle of that face
    /// ([`JoinedBoundary`]).
    pub non_orthogonality: Stat,
    /// Skewness over interior faces.
    pub skewness: Stat,
    /// Face warp.
    pub warp: Stat,
    /// Aspect ratio.
    pub aspect_ratio: Stat,
    /// Volume ratio over interior faces.
    pub volume_ratio: Stat,
    /// Number of cells with a non-positive volume.
    pub negative_volumes: usize,
    /// Number of faces with S_f · d ≤ 0.
    pub inverted_faces: usize,
    /// Faces with non-orthogonality above 70°; the pieces of a joined
    /// boundary face ([`JoinedBoundary`]) count as one face.
    pub non_orthogonal_above_70: usize,
    /// Boundary faces that are a piece of a wall face of their cell and are
    /// judged as that face ([`JoinedBoundary`]).
    pub boundary_pieces_joined: usize,
    /// Interior faces with skewness above 0.9: on these the flow solver
    /// uses its cell-quality remediation (D50, `solver.skewness_limit`).
    pub skewness_above_0_9: usize,
}

impl QualityReport {
    /// Computes the report and the per-cell fields.
    pub fn compute(mesh: &Mesh, geo: &Geometry) -> (Self, CellQuality) {
        let nf = mesh.n_faces();
        let ni = mesh.n_interior_faces();
        let nc = mesh.n_cells;
        let n_owned_face = |f: usize| f < ni && (mesh.neighbour[f] as usize) < nc + mesh.n_halo;
        // periodic faces: the neighbour centroid moved next to the face
        let periodic_shift = |f: usize| {
            mesh.periodic
                .as_ref()
                .filter(|p| f >= p.start && f < ni)
                .map(|p| p.shift[f - p.start])
        };

        // boundary faces of one cell that are pieces of one face
        let joined = JoinedBoundary::of(mesh, geo);

        // (the faces of one pair of cells stand side by side)
        let twin = |f: usize, g: usize| {
            g < ni
                && mesh.owner[g] == mesh.owner[f]
                && mesh.neighbour[g] == mesh.neighbour[f]
                && periodic_shift(f).is_none()
                && periodic_shift(g).is_none()
        };
        let leads = |f: usize| f == 0 || f >= ni || !twin(f, f - 1);
        // area vector and centroid of the face the pieces of a pair make
        let pair = |f: usize| {
            let (mut a, mut e) = (f, f + 1);
            while a > 0 && twin(f, a - 1) {
                a -= 1;
            }
            while twin(f, e) {
                e += 1;
            }
            let s = (a..e).fold([0.0; 3], |s, g| add(s, geo.face_area[g]));
            let (mut x, mut w) = ([0.0; 3], 0.0);
            for g in a..e {
                let part = dot(geo.face_area[g], s).max(0.0);
                x = add(x, scale(geo.face_centroid[g], part));
                w += part;
            }
            (e - a > 1 && w > 0.0).then(|| (s, scale(x, 1.0 / w)))
        };

        // per-face metrics
        let face: Vec<(f64, f64, f64, f64, bool)> = (0..nf)
            .into_par_iter()
            .map(|f| {
                let p = mesh.owner[f] as usize;
                let xp = geo.cell_centroid[p];
                let s = geo.face_area[f];
                let fc = geo.face_centroid[f];
                let d = if let Some(s) = periodic_shift(f) {
                    sub(add(geo.cell_centroid[mesh.neighbour[f] as usize], s), xp)
                } else if n_owned_face(f) {
                    sub(geo.cell_centroid[mesh.neighbour[f] as usize], xp)
                } else {
                    sub(fc, xp)
                };
                let (sp, cp) = if f < ni { pair(f) } else { None }.unwrap_or((s, fc));
                let sd = dot(sp, d);
                let cosang = (sd / (norm(sp) * norm(d))).clamp(-1.0, 1.0);
                let nonorth = if f < ni {
                    cosang.acos().to_degrees()
                } else {
                    joined.non_orthogonality[f - ni]
                };
                let (skew, vr) = if f < ni {
                    // intersection of the centroid line with the face plane
                    let t = dot(sub(cp, xp), sp) / sd;
                    let xi = [xp[0] + t * d[0], xp[1] + t * d[1], xp[2] + t * d[2]];
                    let vp = geo.cell_volume[p];
                    let vn = geo.cell_volume[mesh.neighbour[f] as usize];
                    let vr = if vp > 0.0 && vn > 0.0 {
                        vp.max(vn) / vp.min(vn)
                    } else {
                        f64::INFINITY
                    };
                    (norm(sub(cp, xi)) / norm(d), vr)
                } else {
                    (0.0, 1.0)
                };
                let area = norm(s);
                let n = scale(s, 1.0 / area);
                let warp = mesh
                    .face(f)
                    .iter()
                    .map(|&k| dot(sub(mesh.points[k as usize], fc), n).abs())
                    .fold(0.0, f64::max)
                    / area.sqrt();
                (nonorth, skew, warp, vr, sd <= 0.0)
            })
            .collect();

        let mut cq = CellQuality {
            closure: vec![0.0; nc],
            non_orthogonality: vec![0.0; nc],
            skewness: vec![0.0; nc],
            aspect_ratio: vec![0.0; nc],
            volume_ratio: vec![1.0; nc],
        };
        let mut faces_per_cell = vec![0.0; nc];
        (0..nc)
            .into_par_iter()
            .zip(cq.closure.par_iter_mut())
            .zip(cq.non_orthogonality.par_iter_mut())
            .zip(cq.skewness.par_iter_mut())
            .zip(cq.aspect_ratio.par_iter_mut())
            .zip(cq.volume_ratio.par_iter_mut())
            .zip(faces_per_cell.par_iter_mut())
            .for_each(|((((((c, clo), no), sk), ar), vr), fpc)| {
                let s = geo.closure(mesh, c);
                let mut sum_area = 0.0;
                let (mut dmin, mut dmax) = (f64::INFINITY, 0.0f64);
                let x = geo.cell_centroid[c];
                for (f, _) in mesh.cell_face_iter(c) {
                    sum_area += norm(geo.face_area[f]);
                    *no = no.max(face[f].0);
                    *sk = sk.max(face[f].1);
                    *vr = vr.max(face[f].3);
                    let d = norm(sub(geo.face_centroid[f], x));
                    dmin = dmin.min(d);
                    dmax = dmax.max(d);
                    *fpc += 1.0;
                }
                *clo = norm(s) / sum_area;
                *ar = dmax / dmin;
            });

        let mut shapes = vec![0usize; CellShape::ALL.len()];
        for c in 0..nc {
            let s = mesh.cell_shape(c);
            shapes[CellShape::ALL.iter().position(|&x| x == s).unwrap()] += 1;
        }
        let shapes = CellShape::ALL
            .iter()
            .zip(shapes)
            .filter(|(_, n)| *n > 0)
            .map(|(s, n)| (s.name().to_string(), n))
            .collect();

        let boundaries = mesh
            .boundaries
            .iter()
            .map(|p| {
                let a: Vec<f64> = p.range().map(|f| norm(geo.face_area[f])).collect();
                (
                    p.name.clone(),
                    p.len,
                    foehncraft_core::repro::pairwise_sum(&a),
                )
            })
            .collect();
        let bvol: Vec<f64> = (ni..nf)
            .map(|f| dot(geo.face_centroid[f], geo.face_area[f]) / 3.0)
            .collect();
        let vols = &geo.cell_volume[..nc];
        let nonorth: Vec<f64> = face.iter().map(|x| x.0).collect();
        let skew: Vec<f64> = face[..ni].iter().map(|x| x.1).collect();
        let warp: Vec<f64> = face.iter().map(|x| x.2).collect();
        let vr: Vec<f64> = face[..ni].iter().map(|x| x.3).collect();
        let report = Self {
            cells: nc,
            faces: nf,
            interior_faces: ni,
            boundary_faces: nf - ni,
            points: mesh.n_points(),
            shapes,
            faces_per_cell: Stat::of(&faces_per_cell),
            boundaries,
            bounding_box: mesh.bounding_box(),
            total_volume: foehncraft_core::repro::pairwise_sum(vols),
            boundary_volume: foehncraft_core::repro::pairwise_sum(&bvol),
            volume: Stat::of(vols),
            closure: Stat::of(&cq.closure),
            non_orthogonality: Stat::of(&nonorth),
            skewness: Stat::of(&skew),
            warp: Stat::of(&warp),
            aspect_ratio: Stat::of(&cq.aspect_ratio),
            volume_ratio: Stat::of(&vr),
            negative_volumes: vols.iter().filter(|&&v| v <= 0.0).count(),
            inverted_faces: (face.iter().enumerate())
                .filter(|&(f, x)| x.4 && leads(f))
                .count(),
            non_orthogonal_above_70: nonorth
                .iter()
                .enumerate()
                .filter(|&(f, &a)| {
                    a > 70.0
                        && if f < ni {
                            leads(f)
                        } else {
                            joined.first[f - ni]
                        }
                })
                .count(),
            boundary_pieces_joined: joined.pieces,
            skewness_above_0_9: (skew.iter().enumerate())
                .filter(|&(f, &a)| a > 0.9 && leads(f))
                .count(),
        };
        (report, cq)
    }

    /// `true` if the mesh has no errors (no inverted faces, no non-positive
    /// volumes, every cell closed to `1e-10`).
    pub fn ok(&self) -> bool {
        self.negative_volumes == 0 && self.inverted_faces == 0 && self.closure.max < 1e-10
    }

    /// The report as Markdown.
    pub fn to_markdown(&self, title: &str) -> String {
        let mut s = String::new();
        let _ = writeln!(s, "# Mesh quality: {title}\n");
        let _ = writeln!(
            s,
            "Verdict: **{}**\n",
            if self.ok() {
                "valid"
            } else {
                "INVALID (see errors below)"
            }
        );
        let _ = writeln!(s, "| | |\n|---|---|");
        let _ = writeln!(s, "| cells | {} |", self.cells);
        for (name, n) in &self.shapes {
            let _ = writeln!(s, "| &nbsp;&nbsp;{name} | {n} |");
        }
        let _ = writeln!(
            s,
            "| faces | {} ({} interior, {} boundary) |",
            self.faces, self.interior_faces, self.boundary_faces
        );
        let _ = writeln!(s, "| nodes | {} |", self.points);
        let _ = writeln!(
            s,
            "| faces per cell | {:.0} to {:.0}, mean {:.2} |",
            self.faces_per_cell.min, self.faces_per_cell.max, self.faces_per_cell.mean
        );
        let (lo, hi) = self.bounding_box;
        let _ = writeln!(
            s,
            "| bounding box | ({:.6}, {:.6}, {:.6}) to ({:.6}, {:.6}, {:.6}) |",
            lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]
        );
        let _ = writeln!(s, "| total volume | {:.12e} |", self.total_volume);
        let _ = writeln!(
            s,
            "| volume enclosed by the boundary | {:.12e} (relative difference {:.1e}) |",
            self.boundary_volume,
            ((self.total_volume - self.boundary_volume) / self.total_volume).abs()
        );
        let _ = writeln!(
            s,
            "\n## Boundaries\n\n| boundary | faces | area |\n|---|---:|---:|"
        );
        for (n, k, a) in &self.boundaries {
            let _ = writeln!(s, "| {n} | {k} | {a:.6e} |");
        }
        let _ = writeln!(
            s,
            "\n## Metrics\n\n| metric | min | mean | max | at |\n|---|---:|---:|---:|---:|"
        );
        let row = |s: &mut String, name: &str, st: &Stat, what: &str| {
            let _ = writeln!(
                s,
                "| {name} | {:.4e} | {:.4e} | {:.4e} | {what} {} |",
                st.min, st.mean, st.max, st.max_at
            );
        };
        row(&mut s, "cell volume", &self.volume, "cell");
        row(
            &mut s,
            "closure &#124;ΣS&#124;/Σ&#124;S&#124;",
            &self.closure,
            "cell",
        );
        row(
            &mut s,
            "non-orthogonality (deg)",
            &self.non_orthogonality,
            "face",
        );
        row(&mut s, "skewness", &self.skewness, "face");
        row(&mut s, "face warp", &self.warp, "face");
        row(&mut s, "aspect ratio", &self.aspect_ratio, "cell");
        row(&mut s, "volume ratio", &self.volume_ratio, "face");
        let _ = writeln!(s, "\n## Errors and warnings\n");
        let _ = writeln!(
            s,
            "- cells with non-positive volume: {}",
            self.negative_volumes
        );
        let _ = writeln!(s, "- inverted faces (S·d ≤ 0): {}", self.inverted_faces);
        let _ = writeln!(
            s,
            "- faces with non-orthogonality above 70°: {}",
            self.non_orthogonal_above_70
        );
        if self.boundary_pieces_joined > 0 {
            let _ = writeln!(
                s,
                "- boundary faces that are pieces of one wall face of their cell, judged as that face: {}",
                self.boundary_pieces_joined
            );
        }
        let _ = writeln!(
            s,
            "- faces with skewness above 0.9: {}{}",
            self.skewness_above_0_9,
            if self.skewness_above_0_9 > 0 {
                " (the flow solver treats them with its cell-quality remediation, D50; \
                 an optimised mesh avoids them, Gmsh: `Mesh.OptimizeNetgen = 1`)"
            } else {
                ""
            }
        );
        s
    }
}
