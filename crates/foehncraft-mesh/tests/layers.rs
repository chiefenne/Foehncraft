//! Boundary-fitted layers around immersed bodies (L13 stage 3): the mesh is
//! closed and usable, keeps the volume and the wall area of the body, and
//! the first cells have the height asked for.

use foehncraft_mesh::Mesh;
use foehncraft_mesh::cut::{CutOptions, ImplicitBody, Sphere, cut_both};
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::layers::{
    Foot, LayerOptions, LayeredMesh, WallBody, cell_width, cut_layered, cut_layered_both,
};
use foehncraft_mesh::surface::Surface;
use std::f64::consts::PI;

type P = [f64; 3];

/// A cylinder about z, by formula.
struct Cylinder {
    r: f64,
    c: [f64; 2],
}

impl ImplicitBody for Cylinder {
    fn value(&self, x: P) -> f64 {
        (x[0] - self.c[0]).hypot(x[1] - self.c[1]) - self.r
    }
}

impl WallBody for Cylinder {
    fn closest(&self, x: P) -> Option<Foot> {
        let (dx, dy) = (x[0] - self.c[0], x[1] - self.c[1]);
        let l = dx.hypot(dy).max(1e-300);
        let n = [dx / l, dy / l, 0.0];
        Some(Foot {
            point: [self.c[0] + self.r * n[0], self.c[1] + self.r * n[1], x[2]],
            normal: n,
        })
    }
}

/// A half space through `c` with the outward normal `n`.
struct Plane {
    c: P,
    n: P,
}

impl ImplicitBody for Plane {
    fn value(&self, x: P) -> f64 {
        (0..3).map(|i| (x[i] - self.c[i]) * self.n[i]).sum()
    }
}

impl WallBody for Plane {
    fn closest(&self, x: P) -> Option<Foot> {
        let d = self.value(x);
        Some(Foot {
            point: [0, 1, 2].map(|i| x[i] - d * self.n[i]),
            normal: self.n,
        })
    }
}

/// A prism over the polygon `p` (counter-clockwise, triangles `tri`) from
/// `z0` to `z1`, turned by `a` about z and then by `b` about x (degrees).
fn prism(p: &[[f64; 2]], tri: &[[usize; 3]], z: (f64, f64), a: f64, b: f64) -> Vec<[P; 3]> {
    let (sa, ca) = a.to_radians().sin_cos();
    let (sb, cb) = b.to_radians().sin_cos();
    let at = |i: usize, z: f64| {
        let (x, y) = (ca * p[i][0] - sa * p[i][1], sa * p[i][0] + ca * p[i][1]);
        [x, cb * y - sb * z, sb * y + cb * z]
    };
    let mut t = Vec::new();
    for q in tri {
        t.push([at(q[0], z.1), at(q[1], z.1), at(q[2], z.1)]);
        t.push([at(q[0], z.0), at(q[2], z.0), at(q[1], z.0)]);
    }
    for i in 0..p.len() {
        let j = (i + 1) % p.len();
        t.push([at(i, z.0), at(j, z.0), at(j, z.1)]);
        t.push([at(i, z.0), at(j, z.1), at(i, z.1)]);
    }
    t
}

/// Area and volume of a closed surface.
fn measure(t: &[[P; 3]]) -> (f64, f64) {
    let mut area = 0.0;
    let mut volume = 0.0;
    for q in t {
        let e = |i: usize, k: usize| q[i][k] - q[0][k];
        let c = [
            e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1),
            e(1, 2) * e(2, 0) - e(1, 0) * e(2, 2),
            e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0),
        ];
        area += 0.5 * (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        volume += (q[0][0] * c[0] + q[0][1] * c[1] + q[0][2] * c[2]) / 6.0;
    }
    (area, volume)
}

/// The box from −1 to 1 with `n` cells along each edge; in 2D one cell in
/// z, from 0 to one cell width.
fn cube(kind: Kind, dim: u8, n: usize) -> Mesh {
    let mut s = BoxSpec::new(kind, dim, [n, n, if dim == 2 { 1 } else { n }]);
    s.lower = [-1.0; 3];
    s.upper = [1.0; 3];
    if dim == 2 {
        s.lower[2] = 0.0;
        s.upper[2] = 2.0 / n as f64;
    }
    s.generate().unwrap()
}

fn stack(first: f64, count: usize) -> LayerOptions {
    LayerOptions {
        first_height: first,
        count,
        ..Default::default()
    }
}

/// Builds the layers and checks what every usable mesh has.
fn layered(m: &Mesh, body: &dyn WallBody, opt: &LayerOptions) -> LayeredMesh {
    let l = cut_layered(m, body, &["body".into()], opt).unwrap();
    l.mesh.validate().unwrap();
    let r = &l.report;
    assert_eq!((r.bad_faces, r.bad_cells), (0, 0), "{r:#?}");
    assert!(r.max_closure < 1e-12, "closure {}", r.max_closure);
    assert_eq!(l.mesh.n_cells, l.n_background + r.cells);
    assert_eq!(l.layer.len(), l.mesh.n_cells);
    assert!(l.layer[..l.n_background].iter().all(|&k| k == 0));
    assert_eq!(r.cells, r.columns * opt.count);
    l
}

fn relative(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// Volume and area of a round body come out second order, every part of its
/// wall carries the full stack, and the first cells have the height asked
/// for.
#[test]
fn cylinder_and_sphere() {
    let mut last = (0.0, 0.0);
    // (the columns do not halve one by one, so over two halvings)
    for n in [16, 64] {
        let m = cube(Kind::Hex, 2, n);
        let h = 2.0 / n as f64;
        let c = Cylinder {
            r: 0.55,
            c: [0.03, -0.02],
        };
        let l = layered(&m, &c, &stack(0.1 * h, 6));
        let r = &l.report;
        assert_eq!((r.covered, r.full), (1.0, 1.0));
        assert_eq!(r.rounds, 1);
        let v = relative(4.0 * h - r.fluid_volume, PI * 0.55 * 0.55 * h);
        let a = relative(r.wall_area[0], 2.0 * PI * 0.55 * h);
        assert!(v < 0.01 && a < 0.005, "volume {v} area {a}");
        if n == 64 {
            assert!(last.0 / v > 8.0 && last.1 / a > 8.0, "{last:?} {v} {a}");
        }
        last = (v, a);
        assert!(relative(r.first_height.1, 0.1 * h) < 0.01, "{r:#?}");
        assert!(relative(r.first_height.0, 0.1 * h) < 0.05, "{r:#?}");
    }
    let m = cube(Kind::Hex, 3, 14);
    let h = 2.0 / 14.0;
    let s = Sphere {
        centre: [0.03, -0.02, 0.01],
        radius: 0.55,
        exact: true,
    };
    let l = layered(&m, &s, &stack(0.1 * h, 6));
    let r = &l.report;
    assert!(r.covered > 0.99, "{r:#?}");
    assert!(relative(8.0 - r.fluid_volume, 4.0 / 3.0 * PI * 0.55f64.powi(3)) < 0.02);
    assert!(relative(r.wall_area[0], 4.0 * PI * 0.55 * 0.55) < 0.01);
    assert!(relative(r.first_height.1, 0.1 * h) < 0.01, "{r:#?}");
}

/// The sharp edges of a turned box stay: volume and area are those of the
/// box, on every kind of background cell.
#[test]
fn turned_box_keeps_its_edges() {
    let p = [[-0.4, -0.35], [0.4, -0.35], [0.4, 0.3], [-0.4, 0.3]];
    let t = prism(&p, &[[0, 1, 2], [0, 2, 3]], (-0.4, 0.45), 25.0, 35.0);
    let (area, volume) = measure(&t);
    let s = Surface::new(&t);
    let h = 2.0 / 12.0;
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly] {
        let m = cube(kind, 3, 12);
        let l = layered(&m, &s.body(), &stack(0.1 * h, 5));
        let r = &l.report;
        assert!(r.covered > 0.99, "{kind:?} {r:#?}");
        let v = relative(8.0 - r.fluid_volume, volume);
        let a = relative(r.wall_area[0], area);
        assert!(v < 5e-4 && a < 2e-3, "{kind:?} volume {v} area {a}");
        // columns that end on the edges of the box
        assert!(r.wedges > 0, "{kind:?}");
    }
}

/// The wall faces of a body kept as a solid that lie behind the centre of one
/// of their two cells: the interface of two regions takes the distance to
/// the wall on each side. (For flat walls: on a round one the pieces of a
/// wall face are judged together.)
fn behind_a_centre(m: &Mesh, solid: &dyn Fn(usize) -> bool) -> usize {
    let g = foehncraft_mesh::Geometry::compute(m);
    (0..m.n_interior_faces())
        .filter(|&f| {
            let (o, n) = (m.owner[f] as usize, m.neighbour[f] as usize);
            let from = |c: usize| -> f64 {
                (0..3)
                    .map(|i| (g.face_centroid[f][i] - g.cell_centroid[c][i]) * g.face_area[f][i])
                    .sum()
            };
            solid(o) != solid(n) && (from(o) <= 0.0 || from(n) >= 0.0)
        })
        .count()
}

/// Bodies kept as a solid: the layers and the solid cells share every wall
/// face, and together they fill the box, with and without layers on the
/// inner side of the wall.
#[test]
fn solid_bodies_share_the_wall_faces() {
    let p = [[-0.4, -0.35], [0.4, -0.35], [0.4, 0.3], [-0.4, 0.3]];
    let q = [[0, 1, 2], [0, 2, 3]];
    let t = prism(&p, &q, (-0.4, 0.45), 25.0, 35.0);
    let (area, volume) = measure(&t);
    let turned = Surface::new(&t);
    let flat = Surface::new(&prism(&p, &q, (-1.0, 3.0), 25.0, 0.0));
    let c = Cylinder {
        r: 0.55,
        c: [0.03, -0.02],
    };
    let s = Sphere {
        centre: [0.03, -0.02, 0.01],
        radius: 0.55,
        exact: true,
    };
    let (hb, sb) = (flat.body(), turned.body());
    let bodies: [(&str, &dyn WallBody, f64, f64); 4] = [
        ("cylinder", &c, 2.0 * PI * 0.55, PI * 0.55 * 0.55),
        ("box", &hb, 2.0 * (0.8 + 0.65), 0.8 * 0.65),
        (
            "sphere",
            &s,
            4.0 * PI * 0.55 * 0.55,
            4.0 / 3.0 * PI * 0.55f64.powi(3),
        ),
        ("turned box", &sb, area, volume),
    ];
    // body, background, the largest errors of area and volume, and the
    // least part of the surface with layers inside
    let all = [
        (0, Kind::Hex, 2, 16, (0.003, 0.006), 0.99),
        (0, Kind::Hex, 2, 64, (3e-4, 1e-3), 0.99),
        (0, Kind::Poly, 2, 24, (0.002, 0.004), 0.99),
        (1, Kind::Hex, 2, 24, (1e-9, 1e-9), 0.99),
        (1, Kind::Tet, 2, 24, (1e-9, 1e-9), 0.99),
        (2, Kind::Hex, 3, 14, (0.01, 0.02), 0.9),
        (2, Kind::Poly, 3, 12, (0.01, 0.025), 0.9),
        (3, Kind::Hex, 3, 16, (2e-3, 5e-4), 0.9),
        // (the corners of the box in tetrahedra leave little of them)
        (3, Kind::Tet, 3, 14, (2e-3, 5e-4), 0.0),
    ];
    let mut bad = Vec::new();
    for (k, kind, dim, n, most, least) in all {
        let (name, body, area, volume) = bodies[k];
        let m = cube(kind, dim, n);
        let h = 2.0 / n as f64;
        let deep = if dim == 2 { h } else { 1.0 };
        for count in [0, 4] {
            let opt = LayerOptions {
                solid_count: count,
                solid_first_height: 0.05 * h,
                ..stack(0.1 * h, 6)
            };
            let l = cut_layered_both(&m, body, &["body".into()], &[true], &opt).unwrap();
            l.mesh.validate().unwrap();
            let r = &l.report;
            let v = relative(r.solid_volume[0], volume * deep);
            let a = relative(r.wall_area[0], area * deep);
            let whole = if dim == 2 { 4.0 * h } else { 8.0 };
            let sum = relative(r.solid_volume[0] + r.fluid_volume, whole);
            let inside = if count == 0 { 0.0 } else { least };
            if a > most.0
                || v > most.1
                || sum > 1e-12
                || r.bad_faces + r.bad_cells > 0
                || r.covered < 0.99
                || r.solid_covered < inside
            {
                bad.push(format!("{name} {kind:?} {count}: {a:.1e} {v:.1e} {r:#?}"));
            }
            // no wall is left, the body has its zone
            assert!(l.mesh.boundary("body").is_none());
            let z = l.mesh.zones.iter().position(|z| z == "body").unwrap() as u32;
            for (c, s) in l.solid.iter().enumerate() {
                assert_eq!(l.mesh.cell_zone[c] == z, s.is_some());
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The first layer inside a solid body has the height asked for.
#[test]
fn first_layer_inside_a_solid_body() {
    let c = Cylinder {
        r: 0.55,
        c: [0.03, -0.02],
    };
    let m = cube(Kind::Hex, 2, 40);
    let opt = LayerOptions {
        solid_count: 5,
        solid_first_height: 0.002,
        ..stack(0.005, 6)
    };
    let l = cut_layered_both(&m, &c, &["body".into()], &[true], &opt).unwrap();
    assert!(l.report.solid_full > 0.95, "{:#?}", l.report);
    let g = foehncraft_mesh::Geometry::compute(&l.mesh);
    let (mut height, mut area) = (0.0, 0.0);
    for f in 0..l.mesh.n_interior_faces() {
        let (o, n) = (l.mesh.owner[f] as usize, l.mesh.neighbour[f] as usize);
        let solid = match (l.solid[o], l.solid[n]) {
            (Some(_), None) => o,
            (None, Some(_)) => n,
            _ => continue,
        };
        assert_eq!(l.layer[solid], 1);
        let s = g.face_area[f];
        let d: f64 = (0..3)
            .map(|i| (g.cell_centroid[solid][i] - g.face_centroid[f][i]) * s[i])
            .sum();
        height += 2.0 * d.abs();
        area += s.iter().map(|x| x * x).sum::<f64>().sqrt();
    }
    assert!(relative(height / area, 0.002) < 0.03, "{}", height / area);
}

/// Three fins on a base, turned against the mesh.
fn fins() -> Vec<[P; 3]> {
    let (w, gap, foot, top) = (0.2, 0.3, 0.2, 0.7);
    let mut ring = vec![[-0.6, 0.0], [0.6, 0.0]];
    let mut tri = Vec::new();
    // (from the right: a fin, the base below the gap next to it)
    for k in (0..3).rev() {
        let x = -0.6 + f64::from(k) * (w + gap);
        ring.extend([[x + w, foot], [x + w, top], [x, top], [x, foot]]);
        let i = ring.len() - 4;
        tri.extend([[i, i + 1, i + 2], [i, i + 2, i + 3]]);
    }
    // the base: a fan from its two lower corners
    let on_base: Vec<usize> = (0..3).flat_map(|k| [2 + 4 * k, 5 + 4 * k]).collect();
    for e in on_base.windows(2) {
        tri.push([0, e[0], e[1]]);
    }
    tri.push([0, 1, on_base[0]]);
    prism(&ring, &tri, (-0.6, 0.55), 20.0, 0.0)
}

/// Fins on a base, three to four cells thick, as a wall and kept as a solid:
/// the layers cover them, the inner corners at their feet stay, and each
/// wall face lies between the centres of its two cells.
#[test]
fn fins_on_a_base() {
    let t = fins();
    let s = Surface::new(&t);
    let (area, volume) = measure(&t);
    for (n, solid) in [(32, true), (40, false)] {
        let m = cube(Kind::Hex, 3, n);
        let opt = LayerOptions {
            growth: 1.3,
            ..stack(0.2 / n as f64, 5)
        };
        let l = cut_layered_both(&m, &s.body(), &["fins".into()], &[solid], &opt).unwrap();
        l.mesh.validate().unwrap();
        let r = &l.report;
        let faults = (
            r.bad_faces,
            r.bad_cells,
            behind_a_centre(&l.mesh, &|c| l.solid[c].is_some()),
        );
        assert_eq!(faults, (0, 0, 0), "{n} {solid}: {r:#?}");
        // (where a fin, the base and the end face meet, a column leans over
        // the corner and is longer than the stack is thick; around such a
        // corner a part of the wall may stay bare)
        assert!(r.covered > 0.8 && r.rounds < 16, "{n} {solid}: {r:#?}");
        let left = 8.0 - r.fluid_volume;
        assert!(relative(left, volume) < 2e-3, "{n} {solid}: {left}");
        assert!(relative(r.wall_area[0], area) < 5e-3, "{r:#?}");
    }
    // the cut at the wall, both ways, as `method = "cut"` makes it: before
    // the walls were looked at from both sides, cells along the edges of the
    // fins kept faces behind their centre
    let opt = CutOptions {
        min_fraction: 0.3,
        wall_point: true,
        face_point: true,
    };
    let m = cube(Kind::Hex, 3, 40);
    let c = cut_both(&m, &s.body(), &["fins".into()], &[true], &opt).unwrap();
    let behind = behind_a_centre(&c.mesh, &|k| k >= c.n_fluid);
    assert_eq!((c.report.bad_faces, behind), (0, 0), "{:#?}", c.report);
    assert!(c.report.simplified > 0, "{:#?}", c.report);
}

/// Thick stacks between fins press solid cells at the edges so flat that
/// some find no neighbour to merge into, until a later pass joins that
/// neighbour with another one: they do not count as cells without one (the
/// flow solver refuses a body with such cells as too thin).
#[test]
fn a_solid_cell_merged_in_a_later_pass() {
    let s = Surface::new(&fins());
    let m = cube(Kind::Hex, 3, 36);
    let opt = LayerOptions {
        growth: 1.3,
        ..stack(0.5 / 36.0, 5)
    };
    let l = cut_layered_both(&m, &s.body(), &["fins".into()], &[true], &opt).unwrap();
    let r = &l.report;
    let faults = (r.bad_faces, r.bad_cells, r.solid_merge_failed);
    assert_eq!(faults, (0, 0, 0), "{r:#?}");
}

/// The steepest pair of neighbours (angle between the line of the centroids
/// and the faces they share) and the largest echo of a cell, both in the
/// fluid and in the solid. The echo is what the explicit part of the
/// diffusion through its leaning faces gives a cell back of its own value,
/// over the diagonal of the matrix. From 1 on the value grows from step to
/// step.
fn steepest(l: &LayeredMesh) -> ([f64; 2], [f64; 2]) {
    let m = &l.mesh;
    let g = foehncraft_mesh::Geometry::compute(m);
    let dot = |a: P, b: P| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let less = |a: P, b: P| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let mut pairs: std::collections::BTreeMap<(usize, usize), (P, P, f64)> = Default::default();
    for f in 0..m.n_interior_faces() {
        let v = pairs
            .entry((m.owner[f] as usize, m.neighbour[f] as usize))
            .or_default();
        let (s, x) = (g.face_area[f], g.face_centroid[f]);
        let a = dot(s, s).sqrt();
        for i in 0..3 {
            v.0[i] += s[i];
            v.1[i] += a * x[i];
        }
        v.2 += a;
    }
    let mut most = [0.0f64; 2];
    // Σ d dᵀ / d², Σ d / d², Σ w k, Σ |S|²/(d·S) of every cell
    let mut all = vec![([[0.0; 3]; 3], [0.0; 3], [0.0; 3], 0.0); m.n_cells];
    let mut tell = |c: usize, d: P, s: P, w: f64| {
        let (dd, ds) = (dot(d, d), dot(d, s));
        let v = &mut all[c];
        let k = dot(s, s) / ds;
        for i in 0..3 {
            for j in 0..3 {
                v.0[i][j] += d[i] * d[j] / dd;
            }
            v.1[i] += d[i] / dd;
            v.2[i] += w * (s[i] - k * d[i]);
        }
        v.3 += k;
    };
    for ((o, n), (s, x, a)) in pairs {
        let x = x.map(|v| v / a);
        let (xo, xn) = (g.cell_centroid[o], g.cell_centroid[n]);
        let d = less(xn, xo);
        let back = s.map(|v| -v);
        match (l.solid[o].is_some(), l.solid[n].is_some()) {
            (true, false) | (false, true) => {
                tell(n, less(x, xn), back, 1.0);
                tell(o, less(x, xo), s, 1.0);
            }
            (solid, _) => {
                let c = dot(d, s) / (dot(d, d) * dot(s, s)).sqrt();
                let most = &mut most[usize::from(solid)];
                *most = most.max(c.acos().to_degrees());
                let w = (dot(less(xn, x), s) / dot(d, s)).clamp(0.0, 1.0);
                tell(o, d, s, w);
                tell(n, less(xo, xn), back, 1.0 - w);
            }
        }
    }
    let mut echo = [0.0f64; 2];
    for (c, (a, b, k, sum)) in all.iter().enumerate().filter(|v| v.1.3 > 0.0) {
        // k·A⁻¹b by Cramer's rule
        let det = |a: &[[f64; 3]; 3]| {
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        };
        let whole = det(a);
        let x = [0, 1, 2].map(|j| {
            let mut c = *a;
            for i in 0..3 {
                c[i][j] = b[i];
            }
            det(&c) / whole
        });
        if whole > 0.0 {
            let echo = &mut echo[usize::from(l.solid[c].is_some())];
            *echo = echo.max((dot(x, *k) / sum).abs());
        }
    }
    (most, echo)
}

/// A fin on a plate kept as a solid, straight and turned: an inner corner
/// between them, outer edges and corners all round. The solid cells follow
/// the wall round the inner corner without folding, so nothing but the room
/// limits the stacks; the edges and corners stay; and no cell is of a shape
/// that lets a diffusion equation grow.
#[test]
fn a_fin_on_a_plate() {
    let p = [
        [-0.6, -0.5],
        [0.6, -0.5],
        [0.6, -0.2],
        [0.1, -0.2],
        [0.1, 0.5],
        [-0.1, 0.5],
        [-0.1, -0.2],
        [-0.6, -0.2],
    ];
    let q = [
        [0, 1, 2],
        [0, 2, 3],
        [0, 3, 6],
        [0, 6, 7],
        [3, 4, 5],
        [3, 5, 6],
    ];
    let mut bad = Vec::new();
    for (n, a, b) in [(20, 20.0, 0.0), (24, 0.0, 0.0), (20, 25.0, 35.0)] {
        let t = prism(&p, &q, (-0.55, 0.55), a, b);
        let (area, volume) = measure(&t);
        let s = Surface::new(&t);
        let m = cube(Kind::Hex, 3, n);
        let opt = LayerOptions {
            growth: 1.3,
            ..stack(0.2 / n as f64, 5)
        };
        let l = cut_layered_both(&m, &s.body(), &["fin".into()], &[true], &opt).unwrap();
        l.mesh.validate().unwrap();
        let r = &l.report;
        let (v, w) = (
            relative(r.solid_volume[0], volume),
            relative(r.wall_area[0], area),
        );
        let (angle, echo) = steepest(&l);
        println!(
            "{n} {a} {b}: rounds {} covered {:.4} full {:.4} volume {v:.1e} area {w:.1e} \
             steepest {angle:.1?} echo {echo:.2?}",
            r.rounds, r.covered, r.full
        );
        if r.bad_faces + r.bad_cells + r.solid_merge_failed > 0
            || r.covered < 0.999
            || r.full < 0.95
            || v > 3e-4
            || w > 1e-3
            || angle[0] > 83.0
            || echo[0].max(echo[1]) > 0.9
        {
            bad.push(format!(
                "{n} {a} {b}: {v:.1e} {w:.1e} {angle:?} {echo:?} {r:#?}"
            ));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Two cylinders, the second patch the one with `x > 0`.
struct Pair([Cylinder; 2]);

impl Pair {
    fn near(&self, x: P) -> &Cylinder {
        &self.0[usize::from(x[0] > 0.0)]
    }
}

impl ImplicitBody for Pair {
    fn value(&self, x: P) -> f64 {
        self.near(x).value(x)
    }
    fn patch(&self, x: P) -> usize {
        usize::from(x[0] > 0.0)
    }
}

impl WallBody for Pair {
    fn closest(&self, x: P) -> Option<Foot> {
        self.near(x).closest(x)
    }
}

/// One body kept as a solid next to one that is only a wall.
#[test]
fn a_solid_body_next_to_a_wall() {
    let at = |x: f64| Cylinder {
        r: 0.25,
        c: [x, 0.01],
    };
    let two = Pair([at(-0.5), at(0.5)]);
    let m = cube(Kind::Hex, 2, 30);
    let names = ["core".to_string(), "wall".to_string()];
    let l = cut_layered_both(&m, &two, &names, &[true, false], &stack(0.005, 6)).unwrap();
    l.mesh.validate().unwrap();
    let r = &l.report;
    assert_eq!(r.bad_faces + r.bad_cells, 0);
    assert!(r.covered > 0.99, "{r:#?}");
    let (deep, area) = (2.0 / 30.0, PI * 0.25 * 0.25);
    assert!(relative(r.solid_volume[0], area * deep) < 0.01);
    assert_eq!(r.solid_volume[1], 0.0);
    assert!(relative(4.0 * deep - r.fluid_volume, 2.0 * area * deep) < 0.01);
    assert!(l.mesh.boundary("core").is_none());
    let wall = l.mesh.boundary("wall").unwrap().range().len();
    assert!(wall > 20, "{wall}");
    for a in &r.wall_area {
        assert!(relative(*a, 2.0 * PI * 0.25 * deep) < 0.005, "{r:#?}");
    }
}

/// A half space whose surface runs aslant through the whole box: the layers
/// on both sides end on the faces of the box.
#[test]
fn a_solid_half_space() {
    let mut bad = Vec::new();
    for (n, a, kind) in [
        (25, 25.0f64, Kind::Hex),
        (50, 25.0, Kind::Hex),
        (24, 50.0, Kind::Hex),
        (31, 3.0, Kind::Hex),
        (24, 20.0, Kind::Poly),
    ] {
        let half = Plane {
            c: [0.013, -0.021, 0.0],
            n: [a.to_radians().cos(), a.to_radians().sin(), 0.0],
        };
        let m = cube(kind, 2, n);
        let h = 2.0 / n as f64;
        for count in [0, 6] {
            let opt = LayerOptions {
                solid_count: count,
                solid_first_height: 0.2 * h,
                ..stack(0.2 * h, 6)
            };
            let l = cut_layered_both(&m, &half, &["half".into()], &[true], &opt).unwrap();
            l.mesh.validate().unwrap();
            let r = &l.report;
            let sum = relative(r.solid_volume[0] + r.fluid_volume, 4.0 * h);
            if r.bad_faces + r.bad_cells > 0 || sum > 1e-12 || r.covered < 0.95 {
                bad.push(format!("{n} {a} {kind:?} {count}: {sum:.1e} {r:#?}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// An inner corner: the columns lean into it and cover both walls.
#[test]
fn inner_corner_is_filled() {
    let p = [
        [-0.5, -0.5],
        [0.5, -0.5],
        [0.5, -0.1],
        [-0.1, -0.1],
        [-0.1, 0.5],
        [-0.5, 0.5],
    ];
    let t = prism(
        &p,
        &[[0, 1, 3], [1, 2, 3], [0, 3, 5], [3, 4, 5]],
        (-1.0, 1.0),
        20.0,
        0.0,
    );
    let m = cube(Kind::Hex, 2, 20);
    let s = Surface::new(&t);
    let l = layered(&m, &s.body(), &stack(0.01, 5));
    let r = &l.report;
    assert!(r.covered > 0.99 && r.inner_corners > 0, "{r:#?}");
    // the L has the area 0.64 and the outline 4
    assert!(relative(4.0 * 0.1 - r.fluid_volume, 0.064) < 2e-3);
    assert!(relative(r.wall_area[0], 0.4) < 2e-3);
}

/// Between two plates the stacks get thinner and leave cells of the
/// background in the middle; where nothing fits the wall is a plain cut.
#[test]
fn gap_limits_the_stacks() {
    let two = |gap: f64| {
        let d = 0.5 * gap;
        let q = [[0, 1, 2], [0, 2, 3]];
        let z = (-1.0, 1.0);
        let up = [[-0.5, d], [0.5, d], [0.5, 0.6], [-0.5, 0.6]];
        let low = [[-0.5, -0.6], [0.5, -0.6], [0.5, -d], [-0.5, -d]];
        let mut t = prism(&up, &q, z, 10.0, 0.0);
        t.extend(prism(&low, &q, z, 10.0, 0.0));
        Surface::new(&t)
    };
    let m = cube(Kind::Hex, 2, 20);
    let opt = stack(0.01, 8);
    let wide = two(0.6);
    let l = layered(&m, &wide.body(), &opt);
    assert_eq!(l.report.limited, 0);
    assert!(l.report.full > 0.99, "{:#?}", l.report);
    let mid = two(0.4);
    let l = layered(&m, &mid.body(), &opt);
    let r = &l.report;
    assert!(r.limited > 0 && r.covered > 0.99, "{r:#?}");
    assert!(r.full > 0.4 && r.full < 0.9, "{r:#?}");
    let narrow = two(0.12);
    let l = layered(&m, &narrow.body(), &opt);
    assert!(l.report.covered > 0.5 && l.report.covered < 0.95);
}

/// Between two plates the first layer keeps its height where that is asked
/// for, and the stacks are as high as without.
#[test]
fn the_first_layer_keeps_its_height_in_a_gap() {
    let q = [[0, 1, 2], [0, 2, 3]];
    let z = (-1.0, 1.0);
    let up = [[-0.5, 0.15], [0.5, 0.15], [0.5, 0.6], [-0.5, 0.6]];
    let low = [[-0.5, -0.6], [0.5, -0.6], [0.5, -0.15], [-0.5, -0.15]];
    let mut t = prism(&up, &q, z, 10.0, 0.0);
    t.extend(prism(&low, &q, z, 10.0, 0.0));
    let s = Surface::new(&t);
    let m = cube(Kind::Hex, 2, 20);
    let even = stack(0.01, 8);
    let kept = LayerOptions {
        keep_first: 1,
        ..even
    };
    let (a, b) = (layered(&m, &s.body(), &even), layered(&m, &s.body(), &kept));
    let (a, b) = (a.report, b.report);
    assert!(a.limited > 0 && a.first_height.0 < 0.8 * 0.01, "{a:#?}");
    assert!(b.first_height.0 > 0.97 * 0.01, "{b:#?}");
    assert!(relative(a.fluid_volume, b.fluid_volume) < 1e-12);
    assert_eq!((a.columns, a.full), (b.columns, b.full));
}

/// A plate far thinner than a cell: the background never sees it, the
/// layers do.
#[test]
fn plate_thinner_than_a_cell() {
    let d = 0.005;
    let p = [[-0.5, -d], [0.5, -d], [0.5, d], [-0.5, d]];
    let t = prism(&p, &[[0, 1, 2], [0, 2, 3]], (-1.0, 1.0), 15.0, 0.0);
    let m = cube(Kind::Hex, 2, 20);
    let s = Surface::new(&t);
    let l = layered(&m, &s.body(), &stack(0.02, 5));
    let r = &l.report;
    assert!(r.covered > 0.99, "{r:#?}");
    assert!(relative(0.4 - r.fluid_volume, 1e-3) < 1e-6);
    assert!(relative(r.wall_area[0], 2.02 * 0.1) < 1e-6);
}

/// The layers of an option set: a thickness is filled exactly, the count
/// follows the background cells.
#[test]
fn stack_options() {
    let mut o = stack(0.01, 1);
    o.fill(0.1);
    assert!(relative(o.thickness(), 0.1) < 1e-9);
    assert!((o.growth - 1.2).abs() < 0.08 && o.first_height == 0.01);
    let f = o.fractions();
    assert_eq!((f[0], f[o.count]), (0.0, 1.0));
    assert!(relative(f[1] * o.thickness(), 0.01) < 1e-9);
    o.growth = 1.0;
    o.fill(0.086);
    assert_eq!((o.count, o.growth), (9, 1.0));
    assert!(relative(o.thickness(), 0.086) < 1e-12);
    let mut o = stack(0.01, 1);
    o.count_for(0.1);
    let top = 0.01 * 1.2f64.powi(o.count as i32 - 1);
    assert!((0.04..0.06).contains(&top), "{} {top}", o.count);
    let m = cube(Kind::Hex, 2, 20);
    let c = Cylinder {
        r: 0.5,
        c: [0.0, 0.0],
    };
    let h = cell_width(&m, &c).unwrap();
    assert!((0.07..=0.1001).contains(&h), "{h}");
    let far = Cylinder {
        r: 0.5,
        c: [5.0, 0.0],
    };
    assert!(cell_width(&m, &far).is_none());
    assert!(cut_layered(&m, &c, &["body".into()], &stack(-1.0, 3)).is_err());
}

/// A half-space below a plane.
struct Half {
    p: P,
    n: P,
}

impl ImplicitBody for Half {
    fn value(&self, x: P) -> f64 {
        (0..3).map(|i| (x[i] - self.p[i]) * self.n[i]).sum()
    }
}

impl WallBody for Half {
    fn closest(&self, x: P) -> Option<Foot> {
        let d = self.value(x);
        Some(Foot {
            point: std::array::from_fn(|i| x[i] - d * self.n[i]),
            normal: self.n,
        })
    }
}

/// A 2D mesh can be as deep as it likes in z: the same layers grow on one
/// that is a cell and one that is a hundred cells deep, on a plate that
/// rises across long flat cells and in a gap.
#[test]
fn the_depth_of_a_2d_mesh_does_not_matter() {
    let mesh = |cells: [usize; 3], depth: f64| {
        let mut s = BoxSpec::new(Kind::Hex, 2, cells);
        s.lower = [-1.0, -1.0, 0.0];
        s.upper = [1.0, 1.0, depth];
        s.generate().unwrap()
    };
    let (s, c) = 2.0f64.to_radians().sin_cos();
    let plate = Half {
        p: [0.0, -0.2, 0.0],
        n: [-s, c, 0.0],
    };
    let wall = 2.0 / c;
    let mut cells = Vec::new();
    for depth in [0.02, 2.0] {
        let l = layered(&mesh([12, 100, 1], depth), &plate, &stack(0.01, 5));
        let r = &l.report;
        assert_eq!((r.covered, r.full), (1.0, 1.0), "{r:#?}");
        assert!(relative(r.wall_area[0], wall * depth) < 1e-9);
        assert!(relative(r.first_height.0, 0.01) < 0.01, "{r:#?}");
        cells.push(l.mesh.n_cells);
    }
    assert_eq!(cells[0], cells[1]);
    // four narrow slots between a cylinder and the sides of the mesh
    let ring = |r: f64| Cylinder { r, c: [0.0, 0.0] };
    let slot = |depth: f64| {
        let l = layered(&mesh([50, 50, 1], depth), &ring(0.9), &stack(0.01, 8));
        (l.mesh.n_cells, l.report.limited, l.report.full)
    };
    let (a, b) = (slot(0.04), slot(4.0));
    assert_eq!(a.0, b.0);
    assert!(a.1 > 0 && b.1 > 0, "{a:?} {b:?}");
    assert!(a.2 < 0.95 && (a.2 - b.2).abs() < 0.01, "{a:?} {b:?}");
}

/// The same mesh to the last bit on one thread and on several, on a body
/// that needs thinner stacks in places.
#[test]
fn threads_do_not_change_the_mesh() {
    let ell = [
        [-0.5, -0.5],
        [0.5, -0.5],
        [0.5, -0.1],
        [-0.1, -0.1],
        [-0.1, 0.5],
        [-0.5, 0.5],
    ];
    let tri = [[0, 1, 3], [1, 2, 3], [0, 3, 5], [3, 4, 5]];
    let s = Surface::new(&prism(&ell, &tri, (-0.4, 0.45), 33.9, 78.3));
    let m = cube(Kind::Poly, 3, 8);
    let opt = LayerOptions {
        solid_count: 4,
        solid_first_height: 0.02,
        ..stack(0.02, 8)
    };
    let run = |threads: usize, solid: bool| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
        let l = pool
            .build()
            .unwrap()
            .install(|| cut_layered_both(&m, &s.body(), &["body".into()], &[solid], &opt).unwrap());
        assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0));
        (
            l.report.rounds,
            l.mesh.points,
            l.mesh.owner,
            l.mesh.neighbour,
        )
    };
    for solid in [false, true] {
        let one = run(1, solid);
        assert!(one.0 > 1, "one round only: too easy a body for this test");
        assert!(one == run(3, solid) && one == run(4, solid));
    }
}
