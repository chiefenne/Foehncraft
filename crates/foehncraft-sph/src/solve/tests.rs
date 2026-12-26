//! The passes of the thread solver that save time keep every number: the
//! neighbour lists are those of a plain search, the loads on the walls that
//! come with the accelerations are those of the pass of their own.

use super::*;
use crate::fill;
use std::path::Path;

/// A case of the catalogue with changes.
pub(crate) fn case(file: &str, change: &[(&str, &str)]) -> Case {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/sph");
    // Git on Windows checks the case files out with CRLF
    let mut text = std::fs::read_to_string(dir.join(file))
        .unwrap()
        .replace("\r\n", "\n");
    for (a, b) in change {
        assert!(text.contains(a), "{file}: no `{a}`");
        text = text.replacen(a, b, 1);
    }
    Case::from_toml(&text, &dir).unwrap()
}

/// Cases with particles of several sizes and the bins of a cell in each
/// direction that their lists are searched with: still water with a fine
/// corner in two dimensions, a water column with a fine box at the foot of
/// its block in three, and a case with one size.
pub(crate) fn sized() -> Vec<(Case, usize)> {
    let time = "\n[time]\n";
    let corner = |fine: f64| {
        format!(
            "\n[[refine]]\nshape = \"box\"\nlower = [0.0, 0.0, 0.0]\nupper = [0.3, 0.2, 0.0]\nspacing = {fine}\n{time}"
        )
    };
    let foot = format!(
        "\n[[refine]]\nshape = \"box\"\nlower = [2.0, 0.3, 0.0]\nupper = [2.2, 0.5, 0.2]\nspacing = 0.02\n{time}"
    );
    let still = |fine: f64| {
        case(
            "still_water.toml",
            &[("spacing = 0.02", "spacing = 0.04"), (time, &corner(fine))],
        )
    };
    vec![
        (still(0.012), 2),
        (still(0.01), 3),
        (still(0.008), 4),
        (
            case(
                "column_on_block.toml",
                &[
                    ("spacing = 0.02", "spacing = 0.08\ngrowth = 0.4"),
                    (time, &foot),
                ],
            ),
            3,
        ),
        (case("drum_with_bars.toml", &[]), 1),
    ]
}

/// Cases with loads on walls: walls that turn in two dimensions, a disc in
/// three, and a drop with a surface tension on a wall.
pub(crate) fn loaded() -> Vec<Case> {
    let mut disc = case("disc_in_housing.toml", &[]);
    disc.sph.spacing = 0.0125;
    vec![
        case("drum_with_bars.toml", &[]),
        disc,
        case("drop_on_wall.toml", &[]),
    ]
}

/// The neighbour lists by their definition: of the particles in the 27
/// cells around a particle those within the two smoothing lengths and the
/// skin (the size of a cell with one size), in the order of the cells, of
/// their bins and of the particles.
fn plain<R: PairReal>(s: &Solver<R>) -> (Vec<u32>, Vec<u32>) {
    let (g, l, w, p) = (&s.grid, &s.liquid, &s.walls, &s.pack);
    let several = !l.h.is_empty();
    let skin = R::from_f64(SKIN * s.limits.h);
    let reach2 = R::from_f64(g.size * g.size);
    let (mut ptr, mut list) = (vec![0u32], Vec::new());
    for i in 0..l.x.len() {
        let c = g.coordinates(l.cell[i] as usize / g.per());
        for (start, x, h, own) in [
            (&l.start, &p.x, &p.h, true),
            (&w.start, &p.wx, &p.wh, false),
        ] {
            for (cell, code) in g.around(c) {
                if start.is_empty() {
                    continue;
                }
                let t = s.shift[code as usize];
                let at = [p.x[i][0] - t[0], p.x[i][1] - t[1], p.x[i][2] - t[2]];
                let (from, to) = (start[cell * g.per()], start[(cell + 1) * g.per()]);
                for j in from as usize..to as usize {
                    let d = [at[0] - x[j][0], at[1] - x[j][1], at[2] - x[j][2]];
                    let within = if several {
                        let to = p.h[i] + skin + h[j];
                        to * to
                    } else {
                        reach2
                    };
                    if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < within && !(own && j == i) {
                        list.push(sph::pack(j as u32, code));
                    }
                }
            }
            ptr.push(list.len() as u32);
        }
    }
    (ptr, list)
}

fn lists_of<R: PairReal>(c: &Case, start: &fill::Start, div: usize) {
    let mut s = Solver::<R>::new(c, start.clone(), None).unwrap();
    assert_eq!(s.grid.div, div, "bins of a cell in each direction");
    for round in 0..3 {
        // (the lists of the start, then those of particles that have moved,
        // split and merged)
        for _ in 0..8 * round {
            s.advance().unwrap();
        }
        s.rebuild().unwrap();
        let (ptr, list) = plain(&s);
        let n = s.liquid.x.len();
        println!(
            "{} bins, {n} particles, {} neighbours each",
            s.grid.per(),
            list.len() / n
        );
        assert!(ptr == s.ptr, "the lengths of the lists (round {round})");
        assert!(list == s.list, "the lists (round {round})");
    }
}

/// The lists are those of a plain search, in the same order: the search by
/// bins leaves out only particles that are out of reach. With one size and
/// with cells of 2, 3 and 4 bins in each direction, in two and in three
/// dimensions and in both precisions.
#[test]
fn the_lists_are_those_of_a_plain_search() {
    for (c, div) in sized() {
        let start = fill::start(&c).unwrap();
        lists_of::<f64>(&c, &start, div);
        lists_of::<f32>(&c, &start, div);
    }
}

/// The loads on the walls that come with the accelerations are, bit by bit,
/// those of the pass of their own, and the accelerations are the same with
/// and without them.
#[test]
fn the_loads_come_with_the_accelerations() {
    for c in loaded() {
        let mut s = Solver::<f64>::new(&c, fill::start(&c).unwrap(), None).unwrap();
        for _ in 0..6 {
            s.advance().unwrap();
        }
        let (accel, loads) = s.accelerations_and_loads();
        let bits =
            |a: &[[f64; 3]]| -> Vec<u64> { a.iter().flatten().map(|v| v.to_bits()).collect() };
        let of =
            |l: &[Load]| -> Vec<[f64; 3]> { l.iter().flat_map(|l| [l.force, l.torque]).collect() };
        assert!(!loads.is_empty() && of(&loads).iter().flatten().any(|v| *v != 0.0));
        assert!(
            bits(&accel) == bits(&s.accelerations()),
            "the accelerations"
        );
        assert!(bits(&of(&loads)) == bits(&of(&s.wall_loads())), "the loads");
    }
}
