//! `sph.run` and `sph.fill`: smoothed particle hydrodynamics (L56, step 40;
//! crate `foehncraft-sph`).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_flow::series::Series;
use foehncraft_sph::case::Case;
use foehncraft_sph::detail::{self, Layout};
use foehncraft_sph::fill::{self, Quality};
use foehncraft_sph::output;
use foehncraft_sph::restart::Checkpoint;
use foehncraft_sph::solve::{self, Frame, Monitor, Observer};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The diagnostic of an error of the particle solver (its code is one of
/// `SPH001` to `SPH008`, registered in `foehncraft_flow::diag`).
fn diagnostic(e: foehncraft_sph::Error) -> anyhow::Error {
    let code = diag::info(e.code).map_or(diag::GENERAL, |c| c.code);
    diag::err(Diagnostic::new(code, e.message))
}

fn read_case(path: &Path, ctx: &mut Ctx<'_>) -> Result<Case> {
    ctx.roots.check_read(path, "the particle case")?;
    let text = std::fs::read_to_string(path).map_err(|e| {
        diag::err(Diagnostic::new(
            diag::CASE_FILE,
            format!("{}: {e}", path.display()),
        ))
    })?;
    // surface files are read relative to the case file
    let base = path.parent().map_or_else(PathBuf::new, Path::to_path_buf);
    let case = Case::from_toml(&text, &base).map_err(diagnostic)?;
    for file in case.files() {
        ctx.roots.check_read(&file, "the surface of a shape")?;
    }
    Ok(case)
}

/// Input of `sph.fill`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunInput {
    /// The particle case file (TOML).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

/// Input of `sph.run`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StartInput {
    /// The particle case file (TOML).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
    /// A `restart.sph` of this case to go on from. The end, the outputs, the
    /// backend and the viscosity of the case may have changed; into the
    /// output folder of the earlier run the files go on.
    #[serde(default)]
    pub restart: Option<PathBuf>,
}

impl StartInput {
    fn run(&self) -> RunInput {
        RunInput {
            case: self.case.clone(),
            out: self.out.clone(),
        }
    }
}

/// The lines of a `sph.csv` up to a step, with the header.
fn rows_until(text: &str, step: usize) -> Vec<&str> {
    text.lines()
        .skip(1)
        .filter(|l| {
            l.split(',')
                .next()
                .and_then(|s| s.trim().parse::<usize>().ok())
                .is_some_and(|s| s <= step)
        })
        .collect()
}

impl RunInput {
    fn name(&self, case: &Case) -> String {
        case.sph.name.clone().unwrap_or_else(|| {
            self.case
                .file_stem()
                .map_or("sph".into(), |s| s.to_string_lossy().into_owned())
        })
    }

    fn dir(&self, case: &Case) -> PathBuf {
        self.out
            .clone()
            .unwrap_or_else(|| PathBuf::from("output").join(self.name(case)))
    }

    fn writes(&self, ctx: &mut Ctx<'_>) -> Result<Effects> {
        let c = read_case(&self.case, ctx)?;
        Ok(Effects {
            writes: vec![self.dir(&c)],
            ..Default::default()
        })
    }
}

/// Writes the files of a run as it goes.
struct Files<'a, 'b> {
    dir: PathBuf,
    name: String,
    csv: std::io::BufWriter<std::fs::File>,
    series: Series,
    volume: f64,
    case: &'a Case,
    ctx: &'a mut Ctx<'b>,
    last: Option<Monitor>,
    rows: usize,
    stop: Arc<AtomicUsize>,
    /// `sph_loads.csv`, `sph_gaps.csv` and `sph_budget.csv`
    /// (`foehncraft_sph::detail`), when the case has them.
    detail: Option<[std::io::BufWriter<std::fs::File>; 3]>,
}

fn io(e: impl std::fmt::Display) -> foehncraft_sph::Error {
    foehncraft_sph::Error {
        code: diag::GENERAL,
        message: format!("the results cannot be written: {e}"),
    }
}

impl Files<'_, '_> {
    fn particles(&mut self, f: &Frame) -> Result<(), foehncraft_sph::Error> {
        let path = self.dir.join(format!("sph/particles_{:06}.vtkhdf", f.step));
        write_frame(&path, &self.name, f, self.case, self.volume)?;
        self.series
            .add(f.step, f.time, "particles", &path)
            .map_err(io)
    }
}

#[cfg(feature = "hdf5")]
fn write_frame(
    path: &Path,
    name: &str,
    f: &Frame,
    c: &Case,
    volume: f64,
) -> Result<(), foehncraft_sph::Error> {
    let (dx, h) = (c.sph.spacing, c.sph.smoothing() * c.sph.spacing);
    let densities: Vec<f64> = c.materials().iter().map(|m| m.density).collect();
    output::write_particles(path, name, f, dx, h, volume, &densities).map_err(io)
}

#[cfg(not(feature = "hdf5"))]
fn write_frame(
    path: &Path,
    _: &str,
    _: &Frame,
    _: &Case,
    _: f64,
) -> Result<(), foehncraft_sph::Error> {
    Err(io(format!(
        "{}: this foehn is built without HDF5",
        path.display()
    )))
}

impl Observer for Files<'_, '_> {
    fn monitor(&mut self, m: &Monitor) -> Result<(), foehncraft_sph::Error> {
        writeln!(self.csv, "{}", output::csv_row(m))
            .and_then(|()| self.csv.flush())
            .map_err(io)?;
        if self.rows.is_multiple_of(10) {
            self.ctx.line(&format!(
                "step {:>8}  t = {:.4e} s  dt = {:.2e} s  {} particles  max speed {:.3} m/s",
                m.step, m.time, m.dt, m.particles, m.max_speed
            ));
        }
        self.rows += 1;
        self.last = Some(m.clone());
        Ok(())
    }

    fn frame(&mut self, f: &Frame) -> Result<(), foehncraft_sph::Error> {
        self.particles(f)
    }

    fn checkpoint(&mut self, k: &Checkpoint) -> Result<(), foehncraft_sph::Error> {
        k.write(&self.dir.join("restart.sph"))
    }

    fn detail(&mut self, layout: &Layout, r: &detail::Row) -> Result<(), foehncraft_sph::Error> {
        let Some([loads, gaps, budget]) = &mut self.detail else {
            return Ok(());
        };
        write!(loads, "{}", detail::loads_rows(layout, r))
            .and_then(|()| loads.flush())
            .map_err(io)?;
        if let Some(row) = detail::gaps_row(r) {
            writeln!(gaps, "{row}")
                .and_then(|()| gaps.flush())
                .map_err(io)?;
        }
        writeln!(budget, "{}", detail::budget_row(r))
            .and_then(|()| budget.flush())
            .map_err(io)
    }

    /// The first interrupt ends the run after the step, with its output.
    fn stop(&mut self) -> bool {
        self.stop.load(Ordering::SeqCst) != 0
    }
}

/// `sph.run`.
pub struct Run;

impl Tool for Run {
    const ID: &'static str = "sph.run";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Run a liquid as particles without a mesh (smoothed particle hydrodynamics, weakly compressible, Riemann or density-diffusion stabilisation, particle shifting, fine particles in zones and at walls by splitting and merging; liquid from round and slot nozzles, single or in rows, rings and grids, that may move on a path; 2D or 3D, walls from boxes, spheres, cylinders and STL files that stand, slide or turn) and write `result.json`, `sph.csv` (energies, extent of the liquid, force and torque on every wall), `sph_loads.csv`, `sph_gaps.csv` and `sph_budget.csv` (the load of every wall in push, suction and friction for each of its parts and faces with the wetted share, the empty spaces open to the air or closed off from it, the angular momentum budget of the liquid), the particle files `sph/particles_*.vtkhdf` with `series.json` and `restart.sph`, from which `restart` goes on; returns the result.";
    const CATEGORY: Category = Category::Sph;
    const ACTION: Action = Action::StartRun;
    type Input = StartInput;
    type Output = serde_json::Value;

    fn call(input: StartInput, ctx: &mut Ctx<'_>) -> Result<serde_json::Value> {
        let a = input.run();
        let c = read_case(&a.case, ctx)?;
        let name = a.name(&c);
        let dir = a.dir(&c);
        ctx.roots.check_write(&dir)?;
        let from = match &input.restart {
            Some(p) => {
                ctx.roots.check_read(p, "the restart file")?;
                Some(Checkpoint::read(p).map_err(diagnostic)?)
            }
            None => None,
        };
        let first = from.as_ref().map(|k| k.head.step);
        std::fs::create_dir_all(dir.join("sph"))?;
        let old = match first {
            Some(_) => std::fs::read_to_string(dir.join("sph.csv")).unwrap_or_default(),
            None => String::new(),
        };
        let mut csv = std::io::BufWriter::new(std::fs::File::create(dir.join("sph.csv"))?);
        let walls: Vec<String> = c.wall.iter().map(|w| w.name.clone()).collect();
        writeln!(
            csv,
            "{}",
            output::csv_header(
                &walls,
                !c.nozzle.is_empty(),
                c.energy.is_some(),
                c.wall.iter().any(|w| w.slip.is_some()),
            )
        )?;
        for row in rows_until(&old, first.unwrap_or(0)) {
            writeln!(csv, "{row}")?;
        }
        // the shares of the loads, the empty spaces and the angular momentum,
        // with the rows of a run before up to its restart file
        let tables = [
            ("sph_loads.csv", detail::loads_header()),
            ("sph_gaps.csv", detail::GAPS_HEADER.to_string()),
            ("sph_budget.csv", detail::BUDGET_HEADER.to_string()),
        ];
        let detail = match Layout::new(&c) {
            Some(_) => {
                let open = |(file, header): &(&str, String)| -> Result<_> {
                    let old = match first {
                        Some(_) => std::fs::read_to_string(dir.join(file)).unwrap_or_default(),
                        None => String::new(),
                    };
                    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join(file))?);
                    writeln!(f, "{header}")?;
                    for row in rows_until(&old, first.unwrap_or(0)) {
                        writeln!(f, "{row}")?;
                    }
                    Ok(f)
                };
                let [a, b, c] = &tables;
                Some([open(a)?, open(b)?, open(c)?])
            }
            None => {
                // (no tables of a run before with other outputs)
                for (file, _) in &tables {
                    let _ = std::fs::remove_file(dir.join(file));
                }
                None
            }
        };
        let stop = ctx.interrupts.stop_flag();
        let mut files = Files {
            series: Series::new(&dir, &name, first.map(|s| s + 1)),
            volume: c.sph.spacing.powi(c.sph.dimension as i32),
            dir: dir.clone(),
            name: name.clone(),
            csv,
            case: &c,
            ctx,
            last: None,
            rows: 0,
            stop,
            detail,
        };
        let s = solve::resume(&c, from, &mut files).map_err(diagnostic)?;
        let last = files.last;
        // (nozzles fill the case as it goes: their number at the end)
        let files_end = last
            .as_ref()
            .filter(|m| m.poured.is_some())
            .map(|m| m.particles);
        let loads: serde_json::Map<String, serde_json::Value> = last
            .iter()
            .flat_map(|m| walls.iter().zip(&m.loads))
            .map(|(w, l)| (w.clone(), serde_json::json!(l)))
            .collect();
        let mut warnings = Vec::new();
        if s.lost > 0 {
            let text = match &s.poured {
                None => format!("{} of {} particles left the domain", s.lost, s.particles),
                Some(p) => format!("{} particles left the domain ({:.4e} kg)", s.lost, p.left),
            };
            ctx.line(&format!("{} {text}", diag::SPH_LOST));
            warnings.push(Diagnostic::new(diag::SPH_LOST, text));
        }
        let json = serde_json::json!({
            "format": "foehncraft.sph-result",
            "format_version": 1,
            "case": name,
            "summary": s,
            "final": last,
            "walls": loads,
            "warnings": warnings,
        });
        std::fs::write(
            dir.join("result.json"),
            serde_json::to_string_pretty(&json)? + "\n",
        )?;
        ctx.line(&format!(
            "{name}: {} particles, {} steps to t = {:.4e} s, {:.2} million particle steps per second",
            files_end.unwrap_or(s.particles),
            s.steps,
            s.time,
            s.particle_steps_per_second * 1e-6
        ));
        if let Some(p) = &s.poured {
            ctx.line(&format!(
                "the nozzles poured {:.6e} kg, the flows of the case give {:.6e} kg",
                p.poured, p.asked
            ));
        }
        if !c.refine.is_empty() {
            ctx.line(&format!(
                "{} particles split, {} pairs merged",
                s.split, s.merged
            ));
        }
        // where the time of the steps went
        let p = s.passes;
        let parts = [
            ("velocity slopes", p.strain),
            ("implicit friction", p.friction),
            ("temperature", p.heat),
            ("surface tension", p.films),
            ("forces", p.forces),
            ("densities", p.density),
            ("moves", p.moves),
            ("lists", p.build),
            ("split and merge", p.sizes),
        ];
        let all: f64 = parts.iter().map(|x| x.1).sum();
        if all > 0.0 {
            let shares: Vec<String> = (parts.iter().filter(|x| x.1 >= 0.005 * all))
                .map(|(name, t)| format!("{name} {:.0} %", 100.0 * t / all))
                .collect();
            ctx.line(&format!("time of the steps: {}", shares.join(", ")));
        }
        if let Some(k) = s.friction_iterations {
            ctx.line(&format!("implicit friction: {k:.1} iterations per step"));
        }
        ctx.line(&format!("results in {}", dir.display()));
        Ok(json)
    }

    fn effects(a: &StartInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        a.run().writes(ctx)
    }
}

/// Output of `sph.fill`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct FillOutput {
    /// Liquid particles.
    pub particles: usize,
    /// Wall particles.
    pub wall_particles: usize,
    /// How well the particles fill the shapes.
    pub quality: Quality,
    /// The particle file.
    pub file: PathBuf,
}

/// `sph.fill`.
pub struct Fill;

impl Tool for Fill {
    const ID: &'static str = "sph.fill";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Build only the start of a particle case: fill the shapes with particles (a lattice, or packed to the shape) and the walls, write them as `sph/particles_000000.vtkhdf` and report the number of particles and the density and gradient errors of the arrangement.";
    const CATEGORY: Category = Category::Sph;
    const ACTION: Action = Action::WriteFiles;
    type Input = RunInput;
    type Output = FillOutput;

    fn call(a: RunInput, ctx: &mut Ctx<'_>) -> Result<FillOutput> {
        let c = read_case(&a.case, ctx)?;
        let name = a.name(&c);
        let dir = a.dir(&c);
        ctx.roots.check_write(&dir)?;
        let s = fill::start(&c).map_err(diagnostic)?;
        std::fs::create_dir_all(dir.join("sph"))?;
        let file = dir.join("sph/particles_000000.vtkhdf");
        let (particles, wall_particles, quality) = (s.x.len(), s.walls.len(), s.quality);
        let volume = s.volume;
        write_frame(&file, &name, &Frame::of(&s, &c), &c, volume).map_err(diagnostic)?;
        ctx.line(&format!(
            "{name}: {particles} liquid and {wall_particles} wall particles, density error {:.2} % (rms) {:.2} % (max), gradient error {:.2} % (rms)",
            quality.density_rms * 100.0,
            quality.density_max * 100.0,
            quality.gradient_rms * 100.0
        ));
        Ok(FillOutput {
            particles,
            wall_particles,
            quality,
            file,
        })
    }

    fn effects(a: &RunInput, ctx: &mut Ctx<'_>) -> Result<Effects> {
        a.writes(ctx)
    }
}

#[cfg(test)]
mod tests {
    use crate::{Ctx, call};
    use foehncraft_flow::diag;
    use foehncraft_flow::engine::BuildInfo;
    use serde_json::json;
    use std::path::PathBuf;

    #[test]
    fn sph_codes_are_registered() {
        use foehncraft_sph::codes;
        for c in [
            codes::CASE,
            codes::FILL,
            codes::DIVERGED,
            codes::LOST,
            codes::DEVICE,
            codes::RESTART,
        ] {
            assert!(
                diag::info(c).is_some(),
                "{c} is not in foehncraft_flow::diag"
            );
        }
    }

    #[test]
    fn a_catalogue_case_fills_runs_and_writes_its_files() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let out = std::env::temp_dir().join(format!("foehn-sph-{}", std::process::id()));
        let mut ctx = Ctx::new(BuildInfo::default());
        let case = root.join("examples/cases/sph/still_water.toml");
        let args = json!({"case": case, "out": out});
        let r = call("sph.fill", args.clone(), &mut ctx);
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        assert_eq!(r.result["particles"], 1250);
        let r = call("sph.run", args, &mut ctx);
        assert_eq!(r.status, "finished", "{:?}", r.diagnostics);
        assert_eq!(r.result["summary"]["lost"], 0);
        // the tank carries the weight of the water
        let f = r.result["walls"]["tank"]["force"][1].as_f64().unwrap();
        assert!((f / (-9810.0 * 0.5) - 1.0).abs() < 0.05, "{f}");
        for file in [
            "sph.csv",
            "sph_loads.csv",
            "sph_gaps.csv",
            "sph_budget.csv",
            "result.json",
            "series.json",
            "sph/particles_000000.vtkhdf",
        ] {
            assert!(out.join(file).is_file(), "{file}");
        }
        let _ = std::fs::remove_dir_all(&out);
    }

    /// A run that stops early and goes on into the same folder leaves the
    /// `sph.csv` and the list of particle files of a run that did not stop.
    #[test]
    fn a_restart_goes_on_in_the_same_files() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let dir = std::env::temp_dir().join(format!("foehn-sph-restart-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = std::fs::read_to_string(root.join("examples/cases/sph/still_water.toml"))
            .unwrap()
            .replace("\r\n", "\n");
        let text = text.split("\n[time]").next().unwrap().to_string();
        let case = |end: f64| {
            let p = dir.join(format!("still_{end}.toml"));
            let tail = "[output]\nmonitor_every = 0.01\nparticles_every = 0.02\n";
            std::fs::write(&p, format!("{text}\n[time]\nend = {end}\n{tail}")).unwrap();
            p
        };
        let mut ctx = Ctx::new(BuildInfo::default());
        let (short, long) = (case(0.05), case(0.1));
        let (whole, parts) = (dir.join("whole"), dir.join("parts"));
        let mut go = |a: serde_json::Value| {
            let r = call("sph.run", a, &mut ctx);
            (r.status.to_string(), format!("{:?}", r.diagnostics))
        };
        let ok = |r: (String, String)| assert_eq!(r.0, "finished", "{}", r.1);
        ok(go(json!({"case": long, "out": whole})));
        ok(go(json!({"case": short, "out": parts})));
        let from = parts.join("restart.sph");
        let late = go(json!({"case": short, "out": parts, "restart": from}));
        assert!(late.1.contains("SPH006"), "{}", late.1);
        ok(go(json!({"case": long, "out": parts, "restart": from})));
        let rows = |d: &PathBuf, file: &str| {
            let t = std::fs::read_to_string(d.join(file)).unwrap();
            t.lines().map(str::to_string).collect::<Vec<_>>()
        };
        // the short run has a row and a file more, those of its end
        let (a, b) = (rows(&whole, "sph.csv"), rows(&parts, "sph.csv"));
        assert!(a.len() == 12 && b.len() <= 13, "{} {}", a.len(), b.len());
        assert!(a.iter().all(|r| b.contains(r)), "{a:?}\n{b:?}");
        // the shares of the loads and the empty spaces go on in their files
        // as well (D612)
        for file in ["sph_loads.csv", "sph_gaps.csv"] {
            let (a, b) = (rows(&whole, file), rows(&parts, file));
            assert!(
                a.len() > 11 && a.iter().all(|r| b.contains(r)),
                "{file}: {a:?}\n{b:?}"
            );
        }
        // and the angular momentum; its rate is not known in the first row
        // after the restart, whose row before is not in the restart file
        let momentum = |r: &String| r.split(',').take(3).collect::<Vec<_>>().join(",");
        let (a, b) = (
            rows(&whole, "sph_budget.csv"),
            rows(&parts, "sph_budget.csv"),
        );
        let b: Vec<String> = b.iter().map(momentum).collect();
        assert!(
            a.len() == 12 && a.iter().all(|r| b.contains(&momentum(r))),
            "{a:?}\n{b:?}"
        );
        let gone = a
            .iter()
            .filter(|r| !rows(&parts, "sph_budget.csv").contains(r))
            .count();
        assert!(gone <= 1, "{gone}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
