//! Partitioning and halo layout: every cell owned once, local meshes valid,
//! volumes add up, the halo exchange delivers the neighbours' values,
//! processor faces match pairwise.

use foehncraft_mesh::Geometry;
use foehncraft_mesh::decompose::{HaloPlan, decompose};
use foehncraft_mesh::generate::{BoxSpec, Kind};
use foehncraft_mesh::partition::{Method, PartitionStats, partition};

fn methods() -> Vec<Method> {
    if cfg!(feature = "metis") {
        vec![Method::Rcb, Method::Metis]
    } else {
        vec![Method::Rcb]
    }
}

#[test]
fn decompositions_are_consistent() {
    for kind in [Kind::Hex, Kind::Tet, Kind::Poly, Kind::Mixed] {
        for dim in [2u8, 3] {
            let mut s = BoxSpec::new(kind, dim, [8, 6, 4]);
            s.perturb = 0.2;
            let m = s.generate().unwrap();
            let g = Geometry::compute(&m);
            for method in methods() {
                for parts in [1usize, 2, 3, 5] {
                    let part = partition(&m, &g, parts, method).unwrap();
                    let st = PartitionStats::compute(&m, &part, parts);
                    assert!(st.cells.iter().all(|&c| c > 0));
                    for layers in [1usize, 2] {
                        let name = format!(
                            "{} {dim}D {} {parts} parts {layers} layers",
                            kind.name(),
                            method.name()
                        );
                        let locals = decompose(&m, &part, parts, layers).unwrap();
                        let mut owned = vec![0u32; m.n_cells];
                        let mut vol = 0.0;
                        let mut bfaces = 0;
                        for l in &locals {
                            l.mesh
                                .validate()
                                .unwrap_or_else(|e| panic!("{name}: rank {}: {e}", l.rank));
                            let lg = Geometry::compute(&l.mesh);
                            vol += lg.cell_volume[..l.mesh.n_cells].iter().sum::<f64>();
                            bfaces += l.mesh.n_boundary_faces();
                            for &c in &l.mesh.cell_id[..l.mesh.n_cells] {
                                owned[c as usize] += 1;
                            }
                            // every own cell closed
                            for c in 0..l.mesh.n_cells {
                                let cl = lg.closure(&l.mesh, c);
                                assert!(cl.iter().all(|x| x.abs() < 1e-13), "{name}");
                            }
                            assert_eq!(l.mesh.boundaries.len(), m.boundaries.len());
                        }
                        assert!(owned.iter().all(|&k| k == 1), "{name}");
                        assert!(
                            (vol - g.cell_volume.iter().sum::<f64>()).abs() < 1e-12,
                            "{name}"
                        );
                        assert_eq!(bfaces, m.n_boundary_faces(), "{name}");
                        // exchange the global cell index
                        let plans: Vec<&HaloPlan> = locals.iter().map(|l| &l.halo).collect();
                        let mut fields: Vec<Vec<f64>> = locals
                            .iter()
                            .map(|l| {
                                let mut v = vec![-1.0; l.mesh.cell_id.len()];
                                for (x, &id) in v.iter_mut().zip(&l.mesh.cell_id[..l.mesh.n_cells])
                                {
                                    *x = id as f64;
                                }
                                v
                            })
                            .collect();
                        HaloPlan::exchange_all(&plans, &mut fields);
                        for (l, f) in locals.iter().zip(&fields) {
                            for (c, &v) in f.iter().enumerate() {
                                assert_eq!(
                                    v, l.mesh.cell_id[c] as f64,
                                    "{name}: rank {} cell {c}",
                                    l.rank
                                );
                            }
                            // processor faces pair up
                            for (k, nb) in l.halo.neighbours.iter().enumerate() {
                                let other = &locals[nb.rank];
                                let back = other
                                    .halo
                                    .neighbours
                                    .iter()
                                    .position(|x| x.rank == l.rank)
                                    .unwrap();
                                assert_eq!(
                                    l.processor_faces[k], other.processor_faces[back],
                                    "{name}"
                                );
                                assert_eq!(
                                    nb.send.len(),
                                    other.halo.neighbours[back].recv.len(),
                                    "{name}"
                                );
                            }
                        }
                        if layers == 1 {
                            let total: usize = locals
                                .iter()
                                .map(|l| l.processor_faces.iter().sum::<usize>())
                                .sum();
                            assert_eq!(total, 2 * st.cut_faces, "{name}");
                        }
                    }
                }
            }
        }
    }
}

/// MPI step W10: a mesh with periodic pairs splits into parts in which
/// every periodic face sits once, on the rank of its owner, with the cell
/// behind its partner as neighbour (own or halo), the shift and side of the
/// global face, and the partner where it is on the same rank; the halo
/// delivers the cells behind the partners, and every own face and own and
/// halo cell keeps the global geometry.
#[test]
fn periodic_meshes_decompose() {
    use foehncraft_mesh::decompose::canonical_check;
    use foehncraft_mesh::periodic::{PairSpec, pair};
    let spec = |a: &str, b: &str| PairSpec {
        a: a.into(),
        b: b.into(),
        translation: None,
        rotation: None,
    };
    for (kind, perturb) in [(Kind::Hex, 0.0), (Kind::Poly, 0.15), (Kind::Tet, 0.0)] {
        let mut s = BoxSpec::new(kind, 3, [8, 6, 4]);
        s.perturb = perturb;
        s.periodic = [true, false, true];
        let m = pair(
            &s.generate().unwrap(),
            &[spec("xmin", "xmax"), spec("zmin", "zmax")],
        )
        .unwrap();
        let g = Geometry::compute(&m);
        let per = m.periodic.as_ref().unwrap();
        let at: std::collections::HashMap<u64, usize> = m
            .face_id
            .iter()
            .enumerate()
            .map(|(i, &id)| (id, i))
            .collect();
        for parts in [1usize, 2, 3, 5] {
            let part = partition(&m, &g, parts, Method::Rcb).unwrap();
            for layers in [1usize, 2] {
                let name = format!("{} {parts} parts {layers} layers", kind.name());
                let locals = decompose(&m, &part, parts, layers).unwrap();
                let mut seen = vec![0u32; per.len()];
                let mut cut = 0;
                for l in &locals {
                    let lm = &l.mesh;
                    lm.validate()
                        .unwrap_or_else(|e| panic!("{name}: rank {}: {e}", l.rank));
                    let lp = lm.periodic.as_ref().expect("local periodic faces");
                    assert_eq!(lp.pairs.len(), per.pairs.len(), "{name}");
                    for f in lp.start..lm.n_interior_faces() {
                        let gf = at[&lm.face_id[f]];
                        assert!(m.is_periodic(gf), "{name}: face {f}");
                        seen[gf - per.start] += 1;
                        let (o, n) = (lm.owner[f] as usize, lm.neighbour[f] as usize);
                        assert!(o < lm.n_cells, "{name}: owner of {f} not own");
                        assert_eq!(lm.cell_id[o], m.cell_id[m.owner[gf] as usize], "{name}");
                        assert_eq!(lm.cell_id[n], m.cell_id[m.neighbour[gf] as usize], "{name}");
                        assert_eq!(lp.shift[f - lp.start], per.shift[gf - per.start], "{name}");
                        assert_eq!(lp.side(f), per.side(gf), "{name}");
                        assert_eq!(
                            lp.pairs[lp.pair[f - lp.start] as usize].a,
                            per.pairs[per.pair[gf - per.start] as usize].a,
                            "{name}"
                        );
                        match lp.partner_of(f) {
                            Some(q) => {
                                assert_eq!(
                                    lm.face_id[q],
                                    m.face_id[per.partner[gf - per.start] as usize]
                                );
                                assert_eq!(lp.partner_of(q), Some(f), "{name}");
                            }
                            None => {
                                assert!(n >= lm.n_cells, "{name}: partner missing");
                                cut += 1;
                            }
                        }
                    }
                }
                assert!(
                    seen.iter().all(|&k| k == 1),
                    "{name}: periodic faces not once"
                );
                if parts > 1 {
                    assert!(cut > 0, "{name}: no pair crosses a cut");
                }
                // the halo holds the cells behind the partners
                let plans: Vec<&HaloPlan> = locals.iter().map(|l| &l.halo).collect();
                let mut fields: Vec<Vec<f64>> = locals
                    .iter()
                    .map(|l| {
                        let mut v = vec![-1.0; l.mesh.cell_id.len()];
                        for (x, &id) in v.iter_mut().zip(&l.mesh.cell_id[..l.mesh.n_cells]) {
                            *x = id as f64;
                        }
                        v
                    })
                    .collect();
                HaloPlan::exchange_all(&plans, &mut fields);
                for (l, f) in locals.iter().zip(&fields) {
                    for (c, &v) in f.iter().enumerate() {
                        assert_eq!(
                            v, l.mesh.cell_id[c] as f64,
                            "{name}: rank {} cell {c}",
                            l.rank
                        );
                    }
                }
                for r in canonical_check(&m, &g, &locals) {
                    assert_eq!(
                        (r.differing_faces, r.differing_cells),
                        (0, 0),
                        "{name}: rank {}",
                        r.rank
                    );
                }
            }
        }
    }
}
