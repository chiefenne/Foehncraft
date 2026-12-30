//! Boundary-fitted layers around immersed bodies (L13 stage 3): the mesh is
//! closed and usable, keeps the volume and the wall area of the body, and
//! the first cells have the height asked for.

use foehncraft_mesh::Mesh;
use foehncraft_mesh::cut::{ImplicitBody, Sphere};
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::layers::{Foot, LayerOptions, LayeredMesh, WallBody, cell_width, cut_layered};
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
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
        let l = pool
            .build()
            .unwrap()
            .install(|| cut_layered(&m, &s.body(), &["body".into()], &stack(0.02, 8)).unwrap());
        assert_eq!((l.report.bad_faces, l.report.bad_cells), (0, 0));
        (
            l.report.rounds,
            l.mesh.points,
            l.mesh.owner,
            l.mesh.neighbour,
        )
    };
    let one = run(1);
    assert!(one.0 > 1, "one round only: too easy a body for this test");
    assert!(one == run(3) && one == run(4));
}
