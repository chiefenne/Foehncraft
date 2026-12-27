//! `motion.replay` and `motion.example`: the motion bundle of a moving
//! mesh without flow (engine stage EN0, L55).

use crate::{Action, Category, Ctx, Tool};
use anyhow::Result;
use foehncraft_flow::bundle_example::ExampleSpec;
use foehncraft_flow::replay;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

fn step() -> f64 {
    5.0
}

fn cpu() -> String {
    "cpu".into()
}

/// Input of `motion.replay`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ReplayInput {
    /// The bundle directory (with `motion.json`).
    pub bundle: PathBuf,
    /// Output directory for `replay.json`, `replay.csv` and the frames
    /// (default: none, the report is the output only).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// Step between the replayed angles (degrees).
    #[serde(default = "step")]
    pub step: f64,
    /// VTKHDF frames of the moved mesh per epoch, spread over its angles
    /// (0: none; needs `out`).
    #[serde(default)]
    pub frames: usize,
    /// The device that moves the mesh: `cpu`, `cuda` or `hip`.
    #[serde(default = "cpu")]
    pub backend: String,
    /// Kernel module of a GPU backend (the PTX file of
    /// `gpu/ptx-kernels/build.py`, or the directory of the AMD code
    /// objects); default the one of `[run] ptx`.
    #[serde(default)]
    pub ptx: Option<PathBuf>,
    /// Compute the reference geometry on the host at every angle too and
    /// compare the device's values with it bit for bit (check
    /// `device_against_host`): the check of a GPU against the host.
    #[serde(default)]
    pub check_host: bool,
}

/// Output of `motion.replay`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ReplayOutput {
    /// Every check passed.
    pub passed: bool,
    /// The report: the checks with their worst cases, the epochs and one
    /// row per epoch and angle (as `replay.json`).
    #[schemars(with = "serde_json::Value")]
    pub report: replay::Report,
    /// The failed checks as a diagnostic (MOV008), when one failed.
    #[serde(skip_serializing_if = "Option::is_none")]
    #[schemars(with = "Option<serde_json::Value>")]
    pub diagnostic: Option<foehncraft_flow::diag::Diagnostic>,
    /// The files written.
    pub files: Vec<PathBuf>,
}

/// `motion.replay`.
pub struct Replay;

impl Tool for Replay {
    const ID: &'static str = "motion.replay";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Move a motion bundle through its cycle without flow, as a run would: check positive volumes, the space conservation law, the certificate and the expected volumes.";
    const CATEGORY: Category = Category::Motion;
    const ACTION: Action = Action::WriteFiles;
    type Input = ReplayInput;
    type Output = ReplayOutput;

    /// The output directory, when the input names one.
    fn effects(a: &ReplayInput, _: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: a.out.iter().cloned().collect(),
            ..Default::default()
        })
    }

    fn call(a: ReplayInput, ctx: &mut Ctx<'_>) -> Result<ReplayOutput> {
        ctx.roots.check_read(&a.bundle, "the motion bundle")?;
        if let Some(d) = &a.out {
            ctx.roots.check_write(d)?;
        }
        if a.frames > 0 && a.out.is_none() {
            anyhow::bail!("motion.replay: frames need an output directory (`out`)");
        }
        let o = replay::Options {
            bundle: a.bundle,
            output: a.out.clone(),
            step: a.step,
            backend: a.backend,
            // (the default of `[run] ptx`)
            ptx: a
                .ptx
                .unwrap_or_else(|| foehncraft_flow::case::RunSection::default().ptx),
            frames: a.frames,
            check_host: a.check_host,
        };
        let report = replay::run(&o, &mut |l| ctx.line(l))?;
        let mut files = Vec::new();
        if let Some(d) = &a.out {
            files.push(d.join("replay.json"));
            files.push(d.join("replay.csv"));
            files.extend(report.frames.iter().map(|f| d.join(&f.file)));
            for f in &files[..2] {
                ctx.line(&format!("wrote {}", f.display()));
            }
            if !report.frames.is_empty() {
                ctx.line(&format!(
                    "wrote {} frames to {}",
                    report.frames.len(),
                    d.display()
                ));
            }
        }
        let diagnostic = report.failure();
        match &diagnostic {
            None => ctx.line(&format!(
                "replay passed: {} checks on {} angles in {:.2} s",
                report.checks.len(),
                report.rows.len(),
                report.seconds
            )),
            Some(d) => ctx.line(&format!("{}: {}", d.code, d.message)),
        }
        Ok(ReplayOutput {
            passed: report.passed,
            report,
            diagnostic,
            files,
        })
    }

    fn exit_code(o: &ReplayOutput) -> i32 {
        if o.passed { 0 } else { 2 }
    }
}

/// Input of `motion.example`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExampleInput {
    /// The bundle directory to write (made if missing).
    pub out: PathBuf,
    /// The chamber: dimensions, cell type and intervals (default: 86 mm
    /// bore and stroke, 148 mm rod, compression ratio 10, 12 × 10 × 10
    /// hexahedra, a cycle of 720 degrees); with `layers` the epochs of
    /// layer events (engine stage EN1); with `gate` the square chamber of
    /// the validation case V4, with `fixed_valve` the round cylinder of
    /// the validation case V5 (engine stage EN4).
    #[serde(default)]
    pub chamber: ExampleSpec,
}

/// Output of `motion.example`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct ExampleOutput {
    /// The bundle directory.
    pub bundle: PathBuf,
    /// The files written.
    pub files: Vec<PathBuf>,
}

/// `motion.example`.
pub struct Example;

impl Tool for Example {
    const ID: &'static str = "motion.example";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Write an example motion bundle (a box-shaped chamber with a piston on a crank: one epoch, or with `layers` several epochs with layer events and transfer files; with `valve` a chamber or a channel with a plate valve that closes and opens; with `gate` a square chamber filled through a flat channel with a gate; or with `fixed_valve` a round cylinder with a valve that stays open) for the reader, the replay, the hand-over between epochs and the gallery.";
    const CATEGORY: Category = Category::Motion;
    const ACTION: Action = Action::WriteFiles;
    type Input = ExampleInput;
    type Output = ExampleOutput;

    /// The bundle directory.
    fn effects(a: &ExampleInput, _: &mut Ctx<'_>) -> Result<crate::Effects> {
        Ok(crate::Effects {
            writes: vec![a.out.clone()],
            ..Default::default()
        })
    }

    fn call(a: ExampleInput, ctx: &mut Ctx<'_>) -> Result<ExampleOutput> {
        ctx.roots.check_write(&a.out)?;
        let files = foehncraft_flow::bundle_example::write(&a.out, &a.chamber)?;
        for f in &files {
            ctx.line(&format!("wrote {}", f.display()));
        }
        Ok(ExampleOutput {
            bundle: a.out,
            files,
        })
    }
}
