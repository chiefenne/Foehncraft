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
        parted(),
    ]
}

/// The size of the domain of a case: the scale of the levers of its torques.
pub(crate) fn length_of(c: &Case) -> f64 {
    let s = fill::start(c).unwrap();
    let all = s.x.iter().chain(s.walls.iter().map(|w| &w.x));
    all.map(|x| norm(*x)).fold(0.0, f64::max)
}

/// The drum with bars, with named parts of two walls: the floor of the drum
/// and the rest of it, and a bar in halves.
pub(crate) fn parted() -> Case {
    let part = |name: &str, lower: &str, upper: &str| {
        format!(
            "\n[[wall.part]]\nname = \"{name}\"\nshape = \"box\"\nlower = {lower}\nupper = {upper}\n"
        )
    };
    let floor = part("floor", "[-0.2, -0.2, 0.0]", "[0.2, -0.05, 0.0]");
    let halves = part("inner", "[-0.2, 0.0, 0.0]", "[0.2, 0.06, 0.0]")
        + &part("outer", "[-0.2, 0.06, 0.0]", "[0.2, 0.2, 0.0]");
    case(
        "drum_with_bars.toml",
        &[
            ("radius = 0.1\n", &format!("radius = 0.1\n{floor}")),
            (
                "radius = 0.013\nomega = [0.0, 0.0, 12.0]\n",
                &format!("radius = 0.013\nomega = [0.0, 0.0, 12.0]\n{halves}"),
            ),
        ],
    )
}

/// The shares of the loads add up to the loads, every wall and every
/// component, to 1e-9 of the largest share of the wall (the check line of
/// D612): of its largest force, and for the torques of the larger of its
/// largest torque and its largest force times `length`, the size of the
/// liquid. (A component that is zero by symmetry has no size of its own,
/// and the pair forces that cancel within a share are larger than it.)
pub(crate) fn shares_add_up(
    layout: &crate::detail::Layout,
    shares: &[f64],
    loads: &[Load],
    length: f64,
) {
    use foehncraft_kernels::sph_step::SHARES;
    assert_eq!(shares.len(), layout.width());
    let sums = layout.totals(shares);
    // the largest force and the largest torque of a share of every wall
    let mut largest = vec![[0.0_f64; 2]; loads.len()];
    for bin in 0..layout.bins() {
        let to = &mut largest[layout.of(bin).0];
        for (k, v) in shares[SHARES * bin..][..SHARES].iter().enumerate() {
            let what = k % 6 / 3;
            to[what] = to[what].max(v.abs());
        }
    }
    for (w, (a, b)) in sums.iter().zip(loads).enumerate() {
        for d in 0..3 {
            for (a, b, size) in [
                (a.force[d], b.force[d], largest[w][0]),
                (
                    a.torque[d],
                    b.torque[d],
                    largest[w][1].max(length * largest[w][0]),
                ),
            ] {
                assert!(
                    (a - b).abs() <= 1e-9 * size,
                    "wall {w}, direction {d}: the shares add up to {a}, the load is {b}"
                );
            }
        }
    }
    // (no share is lost: some part has a load)
    assert!(shares.iter().any(|v| *v != 0.0));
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
        let (accel, loads, shares) = s.accelerations_and_loads();
        let bits =
            |a: &[[f64; 3]]| -> Vec<u64> { a.iter().flatten().map(|v| v.to_bits()).collect() };
        let of =
            |l: &[Load]| -> Vec<[f64; 3]> { l.iter().flat_map(|l| [l.force, l.torque]).collect() };
        assert!(!loads.is_empty() && of(&loads).iter().flatten().any(|v| *v != 0.0));
        assert!(
            bits(&accel) == bits(&s.accelerations()),
            "the accelerations"
        );
        let (apart, shares_apart) = s.wall_loads();
        assert!(bits(&of(&loads)) == bits(&of(&apart)), "the loads");
        let bits = |a: &[f64]| -> Vec<u64> { a.iter().map(|v| v.to_bits()).collect() };
        assert!(bits(&shares) == bits(&shares_apart), "the shares");
        let length = length_of(&c);
        shares_add_up(s.detail.as_ref().unwrap(), &shares, &loads, length);
        // the torque about the point of the budget of the steps without a
        // sample: the same accelerations, and the torque of the shares
        let (alone, torque) = s.accelerations_and_torque();
        let bits =
            |a: &[[f64; 3]]| -> Vec<u64> { a.iter().flatten().map(|v| v.to_bits()).collect() };
        assert!(bits(&accel) == bits(&alone), "the accelerations");
        same_torque(torque, &shares, length);
    }
}

/// With the implicit viscous step the walls get the friction of that step
/// on top of the pair sums: the shares hold it, as friction.
#[test]
fn the_shares_hold_the_implicit_friction() {
    let mut c = parted();
    c.sph.viscous = Some(crate::case::ViscousSpec::Implicit);
    c.fluid.viscosity = 0.5;
    let mut s = Solver::<f64>::new(&c, fill::start(&c).unwrap(), None).unwrap();
    let mut dt = 0.0;
    for _ in 0..9 {
        dt = s.advance().unwrap();
    }
    let loads = s.monitor(dt).loads;
    let shares = s.sampled.shares.clone();
    shares_add_up(s.detail.as_ref().unwrap(), &shares, &loads, length_of(&c));
    let bins = shares[..shares.len() - 3].chunks(foehncraft_kernels::sph_step::SHARES);
    assert!(bins.into_iter().any(|b| b[12] != 0.0), "no friction");
}

/// The torque about the point of the budget is that of the shares, to 1e-9
/// of the largest force of a share times the size of the liquid.
pub(crate) fn same_torque(torque: [f64; 3], shares: &[f64], length: f64) {
    let of_shares = crate::detail::about_of(shares);
    let n = shares.len() - 3;
    let force = (shares[..n].iter().enumerate())
        .filter(|(k, _)| k % 6 < 3)
        .map(|(_, v)| v.abs())
        .fold(0.0, f64::max);
    for d in 0..3 {
        assert!(
            (torque[d] - of_shares[d]).abs() <= 1e-9 * length * force,
            "direction {d}: {} alone, {} with the shares",
            torque[d],
            of_shares[d]
        );
    }
}

/// The outputs of the shares change no bit of a run: the particles and the
/// loads of the monitor are the same with `output.loads = false`, and with
/// the rules of `[sph.rules]` all named.
#[test]
fn the_shares_change_no_bit() {
    let run = |c: &Case| {
        let mut s = Solver::<f64>::new(c, fill::start(c).unwrap(), None).unwrap();
        for _ in 0..12 {
            s.advance().unwrap();
        }
        let m = s.monitor(0.0);
        let bits =
            |a: &[[f64; 3]]| -> Vec<u64> { a.iter().flatten().map(|v| v.to_bits()).collect() };
        let loads: Vec<[f64; 3]> = m.loads.iter().flat_map(|l| [l.force, l.torque]).collect();
        let rho: Vec<u64> = s.liquid.rho.iter().map(|v| v.to_bits()).collect();
        (
            bits(&s.liquid.x),
            bits(&s.liquid.v),
            rho,
            bits(&loads),
            s.sampled.shares.len(),
        )
    };
    let with = parted();
    let mut without = with.clone();
    without.output.loads = false;
    let (a, b) = (run(&with), run(&without));
    assert!(a.4 > 0 && b.4 == 0, "shares only where they are wanted");
    assert!(
        (&a.0, &a.1, &a.2, &a.3) == (&b.0, &b.1, &b.2, &b.3),
        "without the shares"
    );
    let rules = |on: bool| {
        let text = format!(
            "max_speed = 2.0\n\n[sph.rules]\npassing = {on}\nholds = {on}\nthin = {on}\nfoam = {on}\n"
        );
        case("drum_with_bars.toml", &[("max_speed = 2.0\n", &text)])
    };
    let plain = case("drum_with_bars.toml", &[]);
    assert!(run(&plain) == run(&rules(true)), "with the rules named");
    assert_eq!(rules(false).sph.rules.bits(), 0);
    assert_eq!(plain.sph.rules.bits(), foehncraft_kernels::sph::RULES);
}
