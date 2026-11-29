//! `radiation.lbl`: the line-by-line reference of spectral gas radiation
//! (RA3), an offline tool: absorption spectra from a HITRAN or HITEMP line
//! list (or an open synthetic list), the exact line-by-line slab between
//! black walls, and spectral Monte Carlo in slabs and boxes.

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_radiation::lbl::boxmc::{self, BoxDomain, BoxWall};
use foehncraft_radiation::lbl::hitran::{self, Filter, Line, Partition, PartitionSet};
use foehncraft_radiation::lbl::slab::{self, McSettings, Slab, SlabWall};
use foehncraft_radiation::lbl::spectrum::{self, Grid, LineShape, Profile, State};
use foehncraft_radiation::lbl::synthetic;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

fn bad(msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::RAD_SPECTRAL, msg.into()).key("lbl"))
}

/// A synthetic line list (open, not the spectrum of any molecule).
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SyntheticSpec {
    /// Molecule the lines are filed under (`H2O` or `CO2`).
    pub molecule: String,
    /// Centres of the two bands (cm⁻¹).
    pub centres: [f64; 2],
    /// Seed of the random lines.
    #[serde(default = "one")]
    pub seed: u64,
}

fn one() -> u64 {
    1
}

/// The wavenumber grid.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GridSpec {
    /// First wavenumber (cm⁻¹).
    pub start: f64,
    /// Last wavenumber (cm⁻¹).
    pub end: f64,
    /// Spacing (cm⁻¹); 0.01 to 0.02 resolves lines at 1 atm.
    pub step: f64,
}

/// A gas state.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StateSpec {
    /// Name, used by the slab layers and the box zones.
    pub name: String,
    /// Temperature (K).
    pub temperature: f64,
    /// Total pressure (Pa).
    #[serde(default = "atm")]
    pub pressure: f64,
    /// Mole fractions by molecule (`H2O`, `CO2`, `CO`); the rest is a
    /// transparent gas that broadens like air.
    pub mole_fractions: BTreeMap<String, f64>,
}

fn atm() -> f64 {
    spectrum::ATM
}

/// A wall of a slab or a box.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct WallSpec {
    /// Temperature (K).
    #[serde(default)]
    pub temperature: f64,
    /// Grey emissivity (1 black).
    #[serde(default = "unit")]
    pub emissivity: f64,
    /// A specular mirror (symmetry plane; box only).
    #[serde(default)]
    pub mirror: bool,
}

fn unit() -> f64 {
    1.0
}

/// A layer of a slab.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LayerSpec {
    /// Thickness (m).
    pub thickness: f64,
    /// The state of the layer (its `name`).
    pub state: String,
    /// The layer is cut into this many equal layers.
    #[serde(default = "one_usize")]
    pub parts: usize,
}

fn one_usize() -> usize {
    1
}

/// Which solution.
#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Solver {
    /// The exact line-by-line slab (black walls).
    Exact,
    /// Spectral Monte Carlo.
    MonteCarlo,
    /// Both, and their difference in standard errors.
    #[default]
    Both,
}

/// Monte Carlo settings.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct McSpec {
    /// Number of bundles.
    #[serde(default = "bundles")]
    pub bundles: u64,
    /// Batches for the standard errors.
    #[serde(default = "batches")]
    pub batches: u32,
    /// Seed.
    #[serde(default = "one")]
    pub seed: u64,
}

impl Default for McSpec {
    fn default() -> Self {
        Self {
            bundles: bundles(),
            batches: batches(),
            seed: 1,
        }
    }
}

fn bundles() -> u64 {
    1_000_000
}
fn batches() -> u32 {
    32
}

/// A slab.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SlabSpec {
    /// Layers from the wall at x = 0.
    pub layers: Vec<LayerSpec>,
    /// Walls at x = 0 and x = L.
    pub walls: [WallSpec; 2],
    /// Which solution.
    #[serde(default)]
    pub solver: Solver,
    /// Monte Carlo settings.
    #[serde(default)]
    pub monte_carlo: McSpec,
}

/// A zone of a box: the cells whose centres lie inside take its state.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ZoneSpec {
    /// Lower corner (m).
    pub min: [f64; 3],
    /// Upper corner (m).
    pub max: [f64; 3],
    /// State name.
    pub state: String,
}

/// A box.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BoxSpec {
    /// Side lengths (m).
    pub size: [f64; 3],
    /// Cells per direction.
    pub cells: [usize; 3],
    /// State of every cell outside the zones.
    pub state: String,
    /// Zones of other states, later zones over earlier ones.
    #[serde(default)]
    pub zones: Vec<ZoneSpec>,
    /// Walls x−, x+, y−, y+, z−, z+.
    pub walls: [WallSpec; 6],
    /// Monte Carlo settings.
    #[serde(default)]
    pub monte_carlo: McSpec,
}

/// The `[lbl]` table of a line-by-line case.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LblSpec {
    /// Line lists in the HITRAN 160-character format (plain `.par`),
    /// relative to the case file.
    #[serde(default)]
    pub lines: Vec<PathBuf>,
    /// Or a synthetic line list.
    #[serde(default)]
    pub synthetic: Vec<SyntheticSpec>,
    /// Partition sums: by molecule (`H2O`, or `H2O/2` for an isotopologue)
    /// a TIPS file of two columns T Q, relative to the case file; the
    /// value `rigid-rotor` takes the rigid-rotor law (synthetic lists only).
    #[serde(default)]
    pub partition: BTreeMap<String, String>,
    /// The wavenumber grid.
    pub grid: GridSpec,
    /// Line cut from the centre (cm⁻¹).
    #[serde(default = "wing")]
    pub wing: f64,
    /// Coarse grid of the line wings, in fine steps (1: all exact).
    #[serde(default = "coarse")]
    pub coarse: usize,
    /// `voigt` or `lorentz`.
    #[serde(default = "voigt")]
    pub profile: String,
    /// Lines weaker than this at the state temperature are left out
    /// (cm⁻¹/(molecule cm⁻²)).
    #[serde(default)]
    pub min_intensity: f64,
    /// Lines weaker than this at 296 K are not read.
    #[serde(default)]
    pub min_intensity_296: f64,
    /// The states.
    pub state: Vec<StateSpec>,
    /// Write every n-th grid point of the spectra into `spectra.csv` (0:
    /// none).
    #[serde(default = "every")]
    pub spectrum_every: usize,
    /// A slab.
    #[serde(default)]
    pub slab: Option<SlabSpec>,
    /// A box.
    #[serde(rename = "box", default)]
    pub boxed: Option<BoxSpec>,
}

fn wing() -> f64 {
    25.0
}
fn coarse() -> usize {
    10
}
fn voigt() -> String {
    "voigt".into()
}
fn every() -> usize {
    10
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct CaseFile {
    lbl: LblSpec,
}

/// Input of `radiation.lbl`.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LblInput {
    /// The case file (TOML with `[lbl]`).
    pub case: PathBuf,
    /// Output directory (default `output/<case name>`).
    #[serde(default)]
    pub out: Option<PathBuf>,
}

impl LblInput {
    fn dir(&self) -> PathBuf {
        self.out.clone().unwrap_or_else(|| {
            PathBuf::from("output").join(
                self.case
                    .file_stem()
                    .map_or("lbl".into(), |s| s.to_string_lossy().into_owned()),
            )
        })
    }
}

/// A state's spectral summary.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct StateOut {
    /// Name.
    pub name: String,
    /// Temperature (K).
    pub temperature: f64,
    /// Planck-mean absorption coefficient at the state temperature (1/m).
    pub planck_mean: f64,
    /// Largest κ on the grid (1/m).
    pub kappa_max: f64,
}

/// The slab result.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct SlabOut {
    /// Total thickness (m).
    pub length: f64,
    /// Exact net flux into the walls (W/m²).
    pub exact_wall_net: Option<[f64; 2]>,
    /// Monte Carlo net flux into the walls (W/m²) and standard errors.
    pub monte_carlo_wall_net: Option<[[f64; 2]; 2]>,
    /// Largest |MC − exact| in standard errors over walls and layers.
    pub largest_deviation_in_errors: Option<f64>,
}

/// The box result.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct BoxOut {
    /// Net power into every wall (W) with its standard error.
    pub wall_power: [[f64; 2]; 6],
    /// Total emitted power (W).
    pub emitted: f64,
    /// Relative closure of the energy account.
    pub balance: f64,
}

/// Output of `radiation.lbl`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct LblOutput {
    /// `foehncraft.lbl`.
    pub format: &'static str,
    /// Lines read and used.
    pub lines: usize,
    /// Lines left out for an unknown lower-state energy.
    pub unknown_energy: u64,
    /// Grid points.
    pub grid_points: usize,
    /// The states.
    pub states: Vec<StateOut>,
    /// The slab.
    pub slab: Option<SlabOut>,
    /// The box.
    #[serde(rename = "box")]
    pub boxed: Option<BoxOut>,
    /// Files written.
    pub files: Vec<PathBuf>,
    /// Wall time (s).
    pub seconds: f64,
}

/// `radiation.lbl`.
pub struct Lbl;

impl Tool for Lbl {
    const ID: &'static str = "radiation.lbl";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Line-by-line reference of gas radiation (RA3): absorption spectra from a HITRAN/HITEMP line list or an open synthetic list (Voigt profiles on a fine wavenumber grid), the exact line-by-line slab and spectral Monte Carlo in slabs and boxes; writes `lbl.json` and CSV files.";
    const CATEGORY: Category = Category::Radiation;
    const ACTION: Action = Action::StartRun;
    type Input = LblInput;
    type Output = LblOutput;

    fn effects(a: &LblInput, _ctx: &mut Ctx<'_>) -> Result<Effects> {
        Ok(Effects {
            writes: vec![a.dir()],
            ..Default::default()
        })
    }

    fn call(a: LblInput, ctx: &mut Ctx<'_>) -> Result<LblOutput> {
        let t0 = Instant::now();
        ctx.roots.check_read(&a.case, "the line-by-line case")?;
        let text = std::fs::read_to_string(&a.case)
            .map_err(|e| bad(format!("cannot read {}: {e}", a.case.display())))?;
        let case: CaseFile =
            toml::from_str(&text).map_err(|e| bad(format!("{}: {e}", a.case.display())))?;
        let base = a.case.parent().unwrap_or(Path::new(".")).to_path_buf();
        let dir = a.dir();
        ctx.roots.check_write(&dir)?;
        run(&case.lbl, &base, &dir, ctx, t0)
    }
}

fn molecule(name: &str) -> Result<u8> {
    hitran::molecule_number(name).ok_or_else(|| bad(format!("unknown molecule `{name}`")))
}

fn run(l: &LblSpec, base: &Path, dir: &Path, ctx: &mut Ctx<'_>, t0: Instant) -> Result<LblOutput> {
    let grid = Grid::new(l.grid.start, l.grid.end, l.grid.step).map_err(|e| bad(e.to_string()))?;
    let profile = match l.profile.as_str() {
        "voigt" => Profile::Voigt,
        "lorentz" => Profile::Lorentz,
        p => return Err(bad(format!("profile `{p}`: use voigt or lorentz"))),
    };
    let shape = LineShape {
        profile,
        wing: l.wing,
        coarse: l.coarse,
        min_intensity: l.min_intensity,
    };
    // lines
    let mut lines: Vec<Line> = Vec::new();
    let mut unknown = 0;
    let filter = Filter {
        nu: [grid.start - l.wing, grid.end() + l.wing],
        min_s296: l.min_intensity_296,
    };
    for p in &l.lines {
        let p = base.join(p);
        ctx.roots.check_read(&p, "a line list")?;
        let c = hitran::read_par(&p, filter, &mut lines).map_err(|e| bad(e.to_string()))?;
        unknown += c.unknown_energy;
        ctx.line(&format!(
            "lines: {} of {} records kept from {}",
            c.kept,
            c.records,
            p.display()
        ));
    }
    for s in &l.synthetic {
        let m = molecule(&s.molecule)?;
        let v = synthetic::example_bands(m, s.centres, s.seed);
        ctx.line(&format!(
            "lines: {} synthetic lines filed as {}",
            v.len(),
            s.molecule
        ));
        lines.extend(
            v.into_iter()
                .filter(|x| x.nu >= filter.nu[0] && x.nu <= filter.nu[1]),
        );
    }
    if lines.is_empty() {
        return Err(bad("no lines: give `lines` or `synthetic`"));
    }
    // partition sums
    let mut q = PartitionSet::default();
    for (k, v) in &l.partition {
        let (name, iso) = match k.split_once('/') {
            Some((n, i)) => (
                n,
                i.parse::<u8>()
                    .map_err(|_| bad(format!("partition key `{k}`")))?,
            ),
            None => (k.as_str(), 1),
        };
        let m = molecule(name)?;
        let p = if v == "rigid-rotor" {
            Partition::Power(if m == 2 || m == 5 { 1.0 } else { 1.5 })
        } else {
            let path = base.join(v);
            ctx.roots.check_read(&path, "a partition-sum table")?;
            Partition::read(&path).map_err(|e| bad(e.to_string()))?
        };
        q.by_iso.insert((m, iso), p);
    }
    // states
    let mut states = Vec::new();
    for s in &l.state {
        let mut x = Vec::new();
        for (n, v) in &s.mole_fractions {
            if !(0.0..=1.0).contains(v) {
                return Err(bad(format!(
                    "state `{}`: mole fraction of {n} in [0, 1]",
                    s.name
                )));
            }
            x.push((molecule(n)?, *v));
        }
        if !(s.temperature > 0.0 && s.pressure > 0.0) {
            return Err(bad(format!(
                "state `{}`: temperature and pressure > 0",
                s.name
            )));
        }
        states.push(State {
            temperature: s.temperature,
            pressure: s.pressure,
            mole_fractions: x,
        });
    }
    let index = |name: &str| -> Result<usize> {
        l.state
            .iter()
            .position(|s| s.name == name)
            .ok_or_else(|| bad(format!("no state named `{name}`")))
    };
    ctx.line(&format!(
        "grid: {} points from {} to {} cm⁻¹, step {} cm⁻¹; {} states",
        grid.n,
        grid.start,
        grid.end(),
        grid.step,
        states.len()
    ));
    let mut spectra = Vec::new();
    let mut out_states = Vec::new();
    for (s, st) in l.state.iter().zip(&states) {
        let k =
            spectrum::absorption(&lines, st, &q, &grid, &shape).map_err(|e| bad(e.to_string()))?;
        let kp = spectrum::planck_mean(&k, &grid, st.temperature);
        let kmax = k.iter().copied().fold(0.0, f64::max);
        ctx.line(&format!(
            "  {}: T {} K, Planck mean {kp:.5e} 1/m",
            s.name, st.temperature
        ));
        out_states.push(StateOut {
            name: s.name.clone(),
            temperature: st.temperature,
            planck_mean: kp,
            kappa_max: kmax,
        });
        spectra.push(k);
    }
    std::fs::create_dir_all(dir)?;
    let mut files = Vec::new();
    if l.spectrum_every > 0 {
        let mut csv = String::from("wavenumber");
        for s in &l.state {
            let _ = write!(csv, ",kappa_{}", s.name);
        }
        csv.push('\n');
        for i in (0..grid.n).step_by(l.spectrum_every) {
            let _ = write!(csv, "{}", grid.eta(i));
            for k in &spectra {
                let _ = write!(csv, ",{:.6e}", k[i]);
            }
            csv.push('\n');
        }
        let p = dir.join("spectra.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
    }
    let wall = |w: &WallSpec| SlabWall {
        temperature: w.temperature,
        emissivity: w.emissivity,
    };
    let mc_of = |m: &McSpec| McSettings {
        bundles: m.bundles,
        batches: m.batches,
        seed: m.seed,
    };
    let mut slab_out = None;
    if let Some(sp) = &l.slab {
        let mut slab = Slab {
            thickness: Vec::new(),
            temperature: Vec::new(),
            spectrum: Vec::new(),
            walls: [wall(&sp.walls[0]), wall(&sp.walls[1])],
        };
        for ly in &sp.layers {
            let k = index(&ly.state)?;
            for _ in 0..ly.parts.max(1) {
                slab.thickness.push(ly.thickness / ly.parts.max(1) as f64);
                slab.temperature.push(states[k].temperature);
                slab.spectrum.push(k);
            }
        }
        let ex = if sp.solver != Solver::MonteCarlo {
            Some(slab::exact(&slab, &spectra, &grid).map_err(|e| bad(e.to_string()))?)
        } else {
            None
        };
        let mc = if sp.solver != Solver::Exact {
            Some(
                slab::monte_carlo(&slab, &spectra, &grid, &mc_of(&sp.monte_carlo))
                    .map_err(|e| bad(e.to_string()))?,
            )
        } else {
            None
        };
        let mut csv = String::from("x_m,thickness_m,temperature_K,state");
        if ex.is_some() {
            csv.push_str(",source_exact_W_m3");
        }
        if mc.is_some() {
            csv.push_str(",source_mc_W_m3,source_mc_error_W_m3");
        }
        csv.push('\n');
        let mut x = 0.0;
        let mut worst: f64 = 0.0;
        for j in 0..slab.thickness.len() {
            let mid = x + 0.5 * slab.thickness[j];
            x += slab.thickness[j];
            let _ = write!(
                csv,
                "{mid:.6e},{:.6e},{},{}",
                slab.thickness[j], slab.temperature[j], l.state[slab.spectrum[j]].name
            );
            if let Some(e) = &ex {
                let _ = write!(csv, ",{:.6e}", e.source[j]);
            }
            if let Some(m) = &mc {
                let _ = write!(csv, ",{:.6e},{:.6e}", m.source[j], m.source_error[j]);
                if let Some(e) = &ex
                    && m.source_error[j] > 0.0
                {
                    worst = worst.max((m.source[j] - e.source[j]).abs() / m.source_error[j]);
                }
            }
            csv.push('\n');
        }
        if let (Some(e), Some(m)) = (&ex, &mc) {
            for s in 0..2 {
                if m.wall_net_error[s] > 0.0 {
                    worst = worst.max((m.wall_net[s] - e.wall_net[s]).abs() / m.wall_net_error[s]);
                }
            }
        }
        let p = dir.join("slab.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        if let Some(e) = &ex
            && l.spectrum_every > 0
        {
            let mut csv = String::from("wavenumber,wall0_net_W_m2_cm,wall1_net_W_m2_cm\n");
            for i in (0..grid.n).step_by(l.spectrum_every) {
                let _ = writeln!(
                    csv,
                    "{},{:.6e},{:.6e}",
                    grid.eta(i),
                    e.spectral_wall_net[0][i],
                    e.spectral_wall_net[1][i]
                );
            }
            let p = dir.join("slab_spectral_flux.csv");
            std::fs::write(&p, csv)?;
            files.push(p);
        }
        if let Some(e) = &ex {
            ctx.line(&format!(
                "slab exact: net flux into the walls {:.6e}, {:.6e} W/m²",
                e.wall_net[0], e.wall_net[1]
            ));
        }
        if let Some(m) = &mc {
            ctx.line(&format!(
                "slab Monte Carlo: {:.6e} ± {:.2e}, {:.6e} ± {:.2e} W/m²",
                m.wall_net[0], m.wall_net_error[0], m.wall_net[1], m.wall_net_error[1]
            ));
        }
        slab_out = Some(SlabOut {
            length: slab.length(),
            exact_wall_net: ex.as_ref().map(|e| e.wall_net),
            monte_carlo_wall_net: mc.as_ref().map(|m| {
                [
                    [m.wall_net[0], m.wall_net_error[0]],
                    [m.wall_net[1], m.wall_net_error[1]],
                ]
            }),
            largest_deviation_in_errors: (ex.is_some() && mc.is_some()).then_some(worst),
        });
    }
    let mut box_out = None;
    if let Some(b) = &l.boxed {
        let n = b.cells[0] * b.cells[1] * b.cells[2];
        if n == 0 || n > 50_000_000 {
            return Err(bad("box: 1 to 5·10⁷ cells"));
        }
        let h = [
            b.size[0] / b.cells[0] as f64,
            b.size[1] / b.cells[1] as f64,
            b.size[2] / b.cells[2] as f64,
        ];
        let base_state = index(&b.state)?;
        let zones: Vec<(usize, &ZoneSpec)> = b
            .zones
            .iter()
            .map(|z| Ok((index(&z.state)?, z)))
            .collect::<Result<_>>()?;
        let mut spec_of = vec![base_state; n];
        for k in 0..b.cells[2] {
            for j in 0..b.cells[1] {
                for i in 0..b.cells[0] {
                    let c = [
                        (i as f64 + 0.5) * h[0],
                        (j as f64 + 0.5) * h[1],
                        (k as f64 + 0.5) * h[2],
                    ];
                    for (s, z) in &zones {
                        if (0..3).all(|d| c[d] >= z.min[d] && c[d] <= z.max[d]) {
                            spec_of[i + b.cells[0] * (j + b.cells[1] * k)] = *s;
                        }
                    }
                }
            }
        }
        let mut walls = [BoxWall::Mirror; 6];
        for (w, s) in walls.iter_mut().zip(&b.walls) {
            if !s.mirror {
                *w = BoxWall::Grey {
                    temperature: s.temperature,
                    emissivity: s.emissivity,
                };
            }
        }
        let dom = BoxDomain {
            size: b.size,
            cells: b.cells,
            temperature: spec_of.iter().map(|&s| states[s].temperature).collect(),
            spectrum: spec_of.clone(),
            walls,
        };
        let r = boxmc::monte_carlo(&dom, &spectra, &grid, &mc_of(&b.monte_carlo))
            .map_err(|e| bad(e.to_string()))?;
        let mut csv = String::from("x_m,y_m,z_m,temperature_K,source_W_m3,source_error_W_m3\n");
        for k in 0..b.cells[2] {
            for j in 0..b.cells[1] {
                for i in 0..b.cells[0] {
                    let c = i + b.cells[0] * (j + b.cells[1] * k);
                    let _ = writeln!(
                        csv,
                        "{:.6e},{:.6e},{:.6e},{},{:.6e},{:.6e}",
                        (i as f64 + 0.5) * h[0],
                        (j as f64 + 0.5) * h[1],
                        (k as f64 + 0.5) * h[2],
                        dom.temperature[c],
                        r.source[c],
                        r.source_error[c]
                    );
                }
            }
        }
        let p = dir.join("box_cells.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        let mut csv = String::from("wall,a,b,net_flux_W_m2,error_W_m2\n");
        for w in 0..6 {
            let (aa, _) = boxmc::wall_axes(w);
            for (pi, (v, e)) in r.wall_net[w].iter().zip(&r.wall_net_error[w]).enumerate() {
                let _ = writeln!(
                    csv,
                    "{w},{},{},{v:.6e},{e:.6e}",
                    pi % b.cells[aa],
                    pi / b.cells[aa]
                );
            }
        }
        let p = dir.join("box_walls.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        let gas: f64 = r.source.iter().sum::<f64>() * h[0] * h[1] * h[2];
        let walls: f64 = r.wall_power.iter().map(|w| w[0]).sum();
        let balance = (gas + walls + r.roulette).abs() / r.emitted;
        for (w, p) in r.wall_power.iter().enumerate() {
            ctx.line(&format!("box wall {w}: net {:.6e} ± {:.2e} W", p[0], p[1]));
        }
        box_out = Some(BoxOut {
            wall_power: r.wall_power,
            emitted: r.emitted,
            balance,
        });
    }
    let out = LblOutput {
        format: "foehncraft.lbl",
        lines: lines.len(),
        unknown_energy: unknown,
        grid_points: grid.n,
        states: out_states,
        slab: slab_out,
        boxed: box_out,
        files: files.clone(),
        seconds: t0.elapsed().as_secs_f64(),
    };
    let p = dir.join("lbl.json");
    let mut out = out;
    out.files.push(p.clone());
    std::fs::write(&p, serde_json::to_string_pretty(&out)? + "\n")?;
    Ok(out)
}
