//! The block grid that follows a relief valve plate (`[mesh_motion] grid
//! = "block"`, relief valve block-mesh stage BV2).
//!
//! The mesh of the case is the block grid of `[mesh.block]` (KoflCraft's
//! shared crate `block-smoother`, one cell layer in z). It keeps one
//! topology for the whole run, no remeshing:
//!
//! - the body's lift moves the block vertices of the plate;
//! - every step the grid follows by the TFI of the topology: the nodes go
//!   to x_s + T(l) − T(l_s), the grid of the last smoothing x_s moved by
//!   the change of the TFI grid T since the lift l_s of that smoothing;
//! - when the lift has moved `smooth_lift` (m, default 0.5 mm; 0: at every
//!   change of the lift) since the last smoothing, or the moved grid has a
//!   cell corner whose sine is below [`GUARD`], the variational smoother
//!   (Garanzha et al. 2021) runs, warm-started from the moved grid, with
//!   the targets of the TFI grid at the current lift: the corners of the
//!   gap keep their small cells, every corner stays valid.
//!
//! The roof's top, the vent's side walls and the plate's underside slide:
//! their nodes move along the wall, so a face there sweeps no volume and
//! the wall keeps its physical velocity (zero, or the plate's along its
//! axis; [`crate::motion`] takes the normal part from the swept volumes
//! and the tangential part from the given wall velocity). The seal lines
//! are held where the TFI puts them, so the seal faces stay the interior
//! faces of `[[mesh_motion.seal]]`.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use block_smoother::plane::{Options, min_corner_sine, smooth};
use block_smoother::topology::{Grid, P2};
use block_smoother::valve::{ValveTopology, lifted};
use foehncraft_mesh::Mesh;
use serde::{Deserialize, Serialize};
use std::time::Instant;

/// A moved grid whose smallest corner sine falls below this is smoothed
/// at once, whatever the lift since the last smoothing.
pub const GUARD: f64 = 0.05;

/// Default lift between two smoothings (m).
pub const SMOOTH_LIFT: f64 = 5e-4;

/// `[mesh_motion] grid`: how the nodes follow the body.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum GridMotion {
    /// Morphing of the mesh of the case (`morphing`, `rigid`, `pin`).
    #[default]
    Morph,
    /// The block grid of `[mesh.block]`: TFI every step, the variational
    /// smoother every `smooth_lift`.
    Block,
}

fn config(msg: impl Into<String>, key: &str) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::MOTION_BODY, msg.into()).key(key))
}

/// What the block motion did in the run.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct BlockSummary {
    /// Smoother calls.
    pub smoothings: u64,
    /// Their descent steps in all.
    pub iterations: u64,
    /// Their seconds in all.
    pub seconds: f64,
    /// Calls the guard forced (a moved grid with a poor corner).
    pub guarded: u64,
    /// Smallest sine of a cell corner over the grids of the run.
    pub min_sine: f64,
    /// Smallest sine of a cell corner of the grid now.
    pub sine: f64,
    /// Lift between smoothings (m).
    pub smooth_lift: f64,
}

/// The block grid of a body that moves the mesh.
pub struct BlockMotion {
    valve: ValveTopology,
    grid: Grid,
    /// The grid of the last smoothing, its TFI grid and its shift (m).
    x_s: Vec<P2>,
    t_s: Vec<P2>,
    lift_s: f64,
    /// The grid now.
    x: Vec<P2>,
    smooth_lift: f64,
    options: Options,
    summary: BlockSummary,
}

impl BlockMotion {
    /// The block motion of `case` on its mesh (the block grid of
    /// `[mesh.block]` at rest).
    pub fn build(case: &FlowCase, mesh: &Mesh) -> Result<Self> {
        let m = case.mesh_motion.as_ref().expect("validated");
        let spec = case.mesh.block.as_ref().ok_or_else(|| {
            config(
                "[mesh_motion] grid = \"block\" moves the block grid of [mesh.block]: the case \
                 needs a [mesh.block] table",
                "mesh_motion.grid",
            )
        })?;
        let section = spec.section().map_err(|e| config(e, "mesh.block"))?;
        let valve = section.topology().map_err(|e| config(e, "mesh.block"))?;
        let grid = Grid::build(&valve.topology).map_err(|e| config(e, "mesh.block"))?;
        let n = grid.nodes;
        let p = &mesh.points;
        if p.len() != 2 * n || (0..n).any(|i| p[i][0] != p[i + n][0] || p[i][1] != p[i + n][1]) {
            return Err(config(
                format!(
                    "[mesh_motion] grid = \"block\": the mesh is not the block grid of \
                     [mesh.block] ({} nodes, the grid has {n} in two layers); leave out \
                     renumbering and other mesh sources",
                    p.len()
                ),
                "mesh_motion.grid",
            ));
        }
        let rest: Vec<P2> = p[..n].iter().map(|q| [q[0], q[1]]).collect();
        let t0 = grid.reference();
        // the held and fixed boundary nodes lie where the topology has them
        let off = grid
            .on_held
            .iter()
            .enumerate()
            .filter(|(_, h)| **h)
            .map(|(i, _)| (rest[i][0] - t0[i][0]).hypot(rest[i][1] - t0[i][1]))
            .fold(0.0, f64::max);
        if off > 1e-9 * section.width {
            return Err(config(
                format!(
                    "[mesh_motion] grid = \"block\": the seal lines of the mesh lie {off:.3e} m \
                     from those of the topology: the mesh is not this block grid"
                ),
                "mesh_motion.grid",
            ));
        }
        let smooth_lift = m.smooth_lift.unwrap_or(SMOOTH_LIFT);
        let options = Options {
            slide: m.slide.unwrap_or(true),
            ..Options::default()
        };
        let sine = min_corner_sine(&grid, &rest);
        Ok(Self {
            valve,
            grid,
            x_s: rest.clone(),
            t_s: t0,
            lift_s: 0.0,
            x: rest,
            smooth_lift,
            options,
            summary: BlockSummary {
                min_sine: sine,
                sine,
                smooth_lift,
                ..BlockSummary::default()
            },
        })
    }

    /// Puts the grid where the plate is `shift` (m) above its place in the
    /// mesh file.
    pub fn follow(&mut self, shift: f64) -> Result<()> {
        let target = self.grid.tfi(&lifted(&self.valve, shift));
        let moved: Vec<P2> = self
            .x_s
            .iter()
            .zip(target.iter().zip(&self.t_s))
            .map(|(a, (t, p))| [a[0] + t[0] - p[0], a[1] + t[1] - p[1]])
            .collect();
        let sine = min_corner_sine(&self.grid, &moved);
        let due = if self.smooth_lift > 0.0 {
            (shift - self.lift_s).abs() >= self.smooth_lift
        } else {
            shift != self.lift_s
        };
        let guard = sine < GUARD;
        if !(due || guard) {
            self.x = moved;
            self.note(sine);
            return Ok(());
        }
        let clock = Instant::now();
        let (x, r) = smooth(&self.grid, &target, &moved, &self.options).map_err(|e| {
            diag::err(Diagnostic::new(
                diag::MOTION_INVERTED,
                format!("the block grid's smoother at the lift shift {shift:.6e} m: {e}"),
            ))
        })?;
        let sine = min_corner_sine(&self.grid, &x);
        self.summary.smoothings += 1;
        self.summary.iterations += r.iterations as u64;
        self.summary.seconds += clock.elapsed().as_secs_f64();
        self.summary.guarded += u64::from(guard && !due);
        if sine <= 0.0 {
            return Err(diag::err(
                Diagnostic::new(
                    diag::MOTION_INVERTED,
                    format!(
                        "the block grid folds at the lift shift {shift:.6e} m even after the \
                         smoother (smallest corner sine {sine:.3e}): the plate has moved past \
                         what the topology of [mesh.block] holds"
                    ),
                )
                .key("mesh.block"),
            ));
        }
        self.x_s = x.clone();
        self.t_s = target;
        self.lift_s = shift;
        self.x = x;
        self.note(sine);
        Ok(())
    }

    fn note(&mut self, sine: f64) {
        self.summary.sine = sine;
        self.summary.min_sine = self.summary.min_sine.min(sine);
    }

    /// The nodes of the mesh now (z as in `base`).
    pub fn points(&self, base: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let n = self.x.len();
        base.iter()
            .enumerate()
            .map(|(i, b)| {
                let p = self.x[i % n];
                [p[0], p[1], b[2]]
            })
            .collect()
    }

    /// What the block motion did.
    pub fn summary(&self) -> &BlockSummary {
        &self.summary
    }

    /// One line for the log.
    pub fn describe(&self) -> String {
        format!(
            "block grid of [mesh.block] ({} cells, {} blocks, {} plate vertices): TFI every \
             step, variational smoother {}, walls {}",
            self.grid.quads.len(),
            self.valve.topology.blocks.len(),
            self.valve.plate.len(),
            if self.smooth_lift > 0.0 {
                format!("every {:.3e} m of lift", self.smooth_lift)
            } else {
                "at every change of the lift".to_string()
            },
            if self.options.slide {
                "sliding (roof top, vent sides, plate underside)"
            } else {
                "held"
            }
        )
    }

    /// The state for a restart file: the grid of the last smoothing and
    /// its shift (the TFI grid follows from them).
    pub fn restart_value(&self) -> serde_json::Value {
        serde_json::json!({
            "lift_s": self.lift_s,
            "x_s": self.x_s,
            "summary": self.summary,
        })
    }

    /// Takes the state of a restart file.
    pub fn restore(&mut self, v: &serde_json::Value) -> Result<()> {
        let fail = |m: &str| {
            config(
                format!("restart file: the block grid state: {m}"),
                "run.restart",
            )
        };
        let lift_s = v["lift_s"].as_f64().ok_or_else(|| fail("no lift"))?;
        let x_s: Vec<P2> =
            serde_json::from_value(v["x_s"].clone()).map_err(|e| fail(&e.to_string()))?;
        if x_s.len() != self.grid.nodes {
            return Err(fail("another grid"));
        }
        if let Ok(s) = serde_json::from_value(v["summary"].clone()) {
            self.summary = s;
        }
        self.t_s = self.grid.tfi(&lifted(&self.valve, lift_s));
        self.lift_s = lift_s;
        self.x = x_s.clone();
        self.x_s = x_s;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blowdown() -> (FlowCase, Mesh) {
        let dir =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow");
        let text = std::fs::read_to_string(dir.join("relief_valve_block_blowdown.toml")).unwrap();
        let case = FlowCase::from_toml(&text, &dir).unwrap();
        let (mesh, _, _) = crate::case::mesh_for(&case, None).unwrap();
        (case, mesh)
    }

    /// Distance of `p` from the line through `a` and `b`.
    fn off_line(a: P2, b: P2, p: P2) -> f64 {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        ((p[0] - a[0]) * dy - (p[1] - a[1]) * dx).abs() / dx.hypot(dy)
    }

    /// Invariant: the grid follows the lift by the TFI below `smooth_lift`
    /// and smooths once the lift has moved that far; no corner folds; the
    /// nodes of the fixed walls stay on their wall lines (they slide), and
    /// the two layers of the mesh keep the same xy.
    #[test]
    fn follows_the_lift_smooths_on_schedule_and_slides() {
        let (case, mesh) = blowdown();
        let mut b = BlockMotion::build(&case, &mesh).unwrap();
        let rest: Vec<P2> = b.x.clone();
        let n = rest.len();
        assert_eq!(mesh.points.len(), 2 * n);

        b.follow(2e-4).unwrap(); // below 0.5 mm: TFI only
        assert_eq!(b.summary().smoothings, 0);
        b.follow(6e-4).unwrap(); // 0.6 mm since the last smoothing
        assert_eq!(b.summary().smoothings, 1);
        b.follow(8e-4).unwrap(); // 0.2 mm since: TFI only
        assert_eq!(b.summary().smoothings, 1);
        b.follow(0.02).unwrap();
        assert_eq!(b.summary().smoothings, 2);
        assert!(b.summary().sine > 0.3, "corner sine {}", b.summary().sine);
        assert!(b.summary().min_sine > 0.0);

        let fixed = ["roof", "xmin", "xmax", "ymin"];
        let names = &b.grid.patch_names;
        let mut checked = 0;
        for f in &b.grid.boundary {
            if !fixed.contains(&names[f.patch].as_str()) {
                continue;
            }
            let [i, j] = f.nodes;
            for k in [i, j] {
                let d = off_line(rest[i], rest[j], b.x[k]);
                assert!(
                    d < 1e-9,
                    "node {k} of {} left its wall by {d:.3e} m",
                    names[f.patch]
                );
            }
            checked += 1;
        }
        assert!(checked > 100, "{checked} wall faces");

        let p = b.points(&mesh.points);
        for i in 0..n {
            assert_eq!([p[i][0], p[i][1]], [p[i + n][0], p[i + n][1]]);
            assert_eq!(p[i][2], mesh.points[i][2]);
            assert_eq!(p[i + n][2], mesh.points[i + n][2]);
        }
    }

    /// Invariant: a restart carries the grid of the last smoothing, so a
    /// restarted motion moves the nodes bit for bit as the one that ran on.
    #[test]
    fn restart_continues_bit_for_bit() {
        let (case, mesh) = blowdown();
        let mut a = BlockMotion::build(&case, &mesh).unwrap();
        a.follow(1e-3).unwrap();
        a.follow(1.2e-3).unwrap();
        let state = a.restart_value();
        let text = serde_json::to_string(&state).unwrap();
        let mut b = BlockMotion::build(&case, &mesh).unwrap();
        b.restore(&serde_json::from_str(&text).unwrap()).unwrap();
        assert_eq!(b.summary(), a.summary());
        for lift in [1.3e-3, 1.9e-3] {
            a.follow(lift).unwrap();
            b.follow(lift).unwrap();
            assert_eq!(
                a.points(&mesh.points),
                b.points(&mesh.points),
                "lift {lift}"
            );
        }
        assert_eq!(a.summary().smoothings, b.summary().smoothings);
    }

    /// Invariant: a mesh that is not the block grid is refused.
    #[test]
    fn another_mesh_is_refused() {
        let (case, mut mesh) = blowdown();
        mesh.points[3][0] += 1e-3;
        let e = BlockMotion::build(&case, &mesh).err().unwrap().to_string();
        assert!(e.contains("not the block grid"), "{e}");
    }
}
