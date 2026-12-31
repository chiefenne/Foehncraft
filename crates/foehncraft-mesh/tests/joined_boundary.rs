//! The non-orthogonality of boundary faces that are pieces of one wall
//! face (`quality::JoinedBoundary`).
//!
//! A polyhedral mesher that keeps a curved wall exact writes the wall face
//! of a thin wall-layer cell as small triangles round the wall point in
//! its middle. Each triangle alone stands far beside the cell centre, so a
//! measure that takes it alone calls nearly every wall face of such a mesh
//! steep. These tests hold the measure to the joined face, and to joining
//! nothing across an edge of the wall. No other test has a cell with
//! several boundary faces on one smooth wall.

use foehncraft_mesh::Geometry;
use foehncraft_mesh::builder::MeshBuilder;
use foehncraft_mesh::geometry::{dot, norm, sub};
use foehncraft_mesh::quality::{JoinedBoundary, QualityReport};

/// Height of the thin cell over its unit square.
const H: f64 = 0.05;

/// One thin cell over the unit square, its top moved by `shear` along x.
/// With `pieces` the bottom is four triangles round a middle point that
/// bulges out by 0.02 (a curved wall), else one quadrilateral. The bottom
/// is the boundary `wall`; `side_on_wall` puts the side at x = 0 there too.
fn thin_cell(shear: f64, pieces: bool, side_on_wall: bool) -> foehncraft_mesh::Mesh {
    let mut p = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    for i in 0..4 {
        p.push([p[i][0] + shear, p[i][1], H]);
    }
    p.push([0.5, 0.5, -0.02]);
    let mut b = MeshBuilder::new(p, 1);
    if pieces {
        for k in 0..4u32 {
            b.add_boundary(&[8, (k + 1) % 4, k], 0, "wall");
        }
    } else {
        b.add_boundary(&[3, 2, 1, 0], 0, "wall");
    }
    b.add_boundary(&[4, 5, 6, 7], 0, "top");
    b.add_boundary(&[0, 1, 5, 4], 0, "side");
    b.add_boundary(&[1, 2, 6, 5], 0, "side");
    b.add_boundary(&[2, 3, 7, 6], 0, "side");
    b.add_boundary(&[3, 0, 4, 7], 0, if side_on_wall { "wall" } else { "side" });
    b.finish().unwrap()
}

/// The angle of every boundary face taken alone, in degrees.
fn alone(mesh: &foehncraft_mesh::Mesh, geo: &Geometry) -> Vec<f64> {
    (mesh.n_interior_faces()..mesh.n_faces())
        .map(|f| {
            let s = geo.face_area[f];
            let d = sub(geo.face_centroid[f], geo.cell_centroid[0]);
            (dot(s, d) / (norm(s) * norm(d))).acos().to_degrees()
        })
        .collect()
}

/// A thin cell that sits squarely on a curved wall is not steep, although
/// each of the four pieces of its wall face alone is above 80 degrees.
/// Breaks when the measure takes the pieces one by one again: the count is
/// then 4 and the largest angle above 80.
#[test]
fn the_pieces_of_a_wall_face_are_judged_as_one_face() {
    let mesh = thin_cell(0.0, true, false);
    let geo = Geometry::compute(&mesh);
    let steep = alone(&mesh, &geo).iter().filter(|&&a| a > 80.0).count();
    assert_eq!(steep, 4, "the pieces alone are steep");
    let (q, cells) = QualityReport::compute(&mesh, &geo);
    assert!(q.ok());
    assert_eq!(q.boundary_faces, 9);
    assert_eq!(q.boundary_pieces_joined, 4);
    assert!(
        q.to_markdown("thin cell")
            .contains("judged as that face: 4")
    );
    assert_eq!(q.non_orthogonal_above_70, 0);
    // the bulge moves the cell centre a little below the middle of the
    // sides: they read 0.4 degrees, the joined wall face 0
    assert!(q.non_orthogonality.max < 1.0, "{}", q.non_orthogonality.max);
    assert!(cells.non_orthogonality[0] < 1.0);
    let joined = JoinedBoundary::of(&mesh, &geo);
    assert_eq!(joined.first.iter().filter(|&&f| !f).count(), 3);
    assert!(joined.non_orthogonality[..4].iter().all(|&a| a < 1e-4));
}

/// A joined face that is steep counts once, not once per piece. The top of
/// the cell is moved by four heights: the wall face, the top and the two
/// slanted sides are at 76 degrees. Breaks when the count takes pieces
/// (7) or when a steep joined face is lost (3).
#[test]
fn a_steep_joined_face_counts_once() {
    let mesh = thin_cell(4.0 * H, true, false);
    let geo = Geometry::compute(&mesh);
    let (q, _) = QualityReport::compute(&mesh, &geo);
    assert!(q.ok());
    assert_eq!(q.non_orthogonal_above_70, 4);
    assert!(
        (q.non_orthogonality.max - 76.0).abs() < 1.5,
        "{}",
        q.non_orthogonality.max
    );
}

/// Two faces of a cell on one boundary that meet at an edge of the wall
/// stay two faces: joined, the bottom and the narrow side of the thin cell
/// would read about 42 degrees instead of 0. Breaks when faces are joined
/// by cell and boundary alone, without the angle between them.
#[test]
fn faces_on_two_sides_of_an_edge_of_the_wall_stay_apart() {
    let mesh = thin_cell(0.0, false, true);
    let geo = Geometry::compute(&mesh);
    let joined = JoinedBoundary::of(&mesh, &geo);
    assert!(joined.first.iter().all(|&f| f));
    for (a, b) in joined.non_orthogonality.iter().zip(alone(&mesh, &geo)) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    let (q, _) = QualityReport::compute(&mesh, &geo);
    assert_eq!(q.boundary_pieces_joined, 0);
    assert!(!q.to_markdown("thin cell").contains("judged as that face"));
    assert!(
        q.non_orthogonality.max < 1e-4,
        "{}",
        q.non_orthogonality.max
    );
}

/// The pieces of a bent wall face take the distance of the face they form;
/// pieces in one plane, and faces that stand alone, keep their own to the
/// last bit. Breaks when the distance is taken from a single piece (the
/// four planes pass the centre at 0.96 of the distance of the joined face),
/// or when flat pieces are touched, which would change the last digits of
/// every mesh with two coplanar faces on one cell.
#[test]
fn the_pieces_of_a_bent_wall_face_have_one_distance() {
    let mesh = thin_cell(0.0, true, false);
    let geo = Geometry::compute(&mesh);
    let joined = JoinedBoundary::of(&mesh, &geo);
    // the joined face lies at the mean height of the pyramid, -0.02/3 at
    // the centroids of its pieces, and faces straight down
    let y = geo.cell_centroid[0][2] + 0.02 / 3.0;
    for fb in 0..4 {
        let d = joined.distance(fb).expect("a piece of the wall face");
        assert!((d - y).abs() < 1e-12, "{d} {y}");
        let s = geo.face_area[fb];
        let own = dot(s, sub(geo.face_centroid[fb], geo.cell_centroid[0])) / norm(s);
        assert!((own - y).abs() > 1e-5, "{own} {y}");
    }
    assert!((4..9).all(|fb| joined.distance(fb).is_none()));
    // the same four pieces in one plane
    let mut flat = mesh.clone();
    flat.points[8][2] = 0.0;
    let joined = JoinedBoundary::of(&flat, &Geometry::compute(&flat));
    assert_eq!(joined.pieces, 4);
    assert!((0..9).all(|fb| joined.distance(fb).is_none()));
}
