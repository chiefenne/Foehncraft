//! `radiation.lbl`: the line-by-line reference of spectral gas radiation
//! (RA3), an offline tool: absorption spectra from a HITRAN or HITEMP line
//! list (or an open synthetic list), the exact line-by-line slab between
//! black walls, and spectral Monte Carlo in slabs and boxes; from the
//! spectra the FSCK slab, k-distribution tables and our own fitted WSGG
//! coefficients (RA3 part 2).

use crate::{Action, Category, Ctx, Effects, Tool};
use anyhow::Result;
use foehncraft_flow::diag::{self, Diagnostic};
use foehncraft_radiation::lbl::boxmc::{self, BoxDomain, BoxWall};
use foehncraft_radiation::lbl::hitran::{self, Filter, Line, Partition, PartitionSet};
use foehncraft_radiation::lbl::kdist::{self, GQuadrature};
use foehncraft_radiation::lbl::slab::{self, McSettings, Slab, SlabWall};
use foehncraft_radiation::lbl::spectrum::{self, Grid, LineShape, Profile, State};
use foehncraft_radiation::lbl::synthetic;
use foehncraft_radiation::lbl::table::{self as ktable, TableModel};
use foehncraft_radiation::lbl::wsgg_fit::{self, FitSettings};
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
    /// Also solve the slab with the FSCK method (black walls) and compare
    /// it with the exact line-by-line slab.
    #[serde(default)]
    pub fsck: Option<FsckSpec>,
    /// Also solve the slab with the rank-correlated SLW model (black
    /// walls) and compare it with the exact slab.
    #[serde(default)]
    pub slw: Option<SlwSpec>,
}

/// The SLW model of the slab.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SlwSpec {
    /// Number of grey gases (besides the transparent one).
    #[serde(default = "slw_gases")]
    pub gases: usize,
    /// Smallest and largest supplemental absorption cross section (m²/mol).
    #[serde(default = "slw_range")]
    pub cross_sections: [f64; 2],
    /// The reference state (default: the state of the hottest layer).
    #[serde(default)]
    pub reference: Option<String>,
    /// The reference temperature (K; default: that of the reference state).
    #[serde(default)]
    pub t0: Option<f64>,
    /// `reference` (the spectrum of the reference state orders every layer)
    /// or `rank` (every layer's own spectrum, rank-correlated model of
    /// Solovjov et al. 2017; T₀ is then the fixed blackbody temperature).
    #[serde(default)]
    pub correlation: Correlation,
    /// Also solve with each of these numbers of grey gases and write the
    /// wall fluxes against the exact slab to slw_convergence.csv.
    #[serde(default)]
    pub convergence: Vec<usize>,
}

fn slw_gases() -> usize {
    10
}
fn slw_range() -> [f64; 2] {
    [1e-5, 100.0]
}

/// Tables of the absorption-line blackbody distribution function F(C) of
/// the states (the SLW tables).
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AlbdfSpec {
    /// Absorption cross sections C (m²/mol), evenly spaced in the logarithm.
    pub cross_sections: PathRange,
    /// Blackbody temperatures T_b (K); empty: each state at its own
    /// temperature.
    #[serde(default)]
    pub planck_temperatures: Vec<f64>,
}

/// An FSCK or SLW look-up table over temperatures and mole fractions
/// (RA4), written as JSON for the flow solver.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TableSpec {
    /// `fsck` or `slw`.
    pub model: String,
    /// FSCK: g points (even).
    #[serde(default = "g_points")]
    pub points: usize,
    /// FSCK: split of the two Gauss–Legendre panels.
    #[serde(default = "g_split")]
    pub split: f64,
    /// SLW: grey gases besides the transparent one.
    #[serde(default = "slw_gases")]
    pub gases: usize,
    /// SLW: smallest and largest supplemental cross section (m²/mol).
    #[serde(default = "slw_range")]
    pub cross_sections: [f64; 2],
    /// FSCK: number of spectral groups (multi-group FSCK, Zhang & Modest
    /// 2003; default 1). The spectrum is split by how the absorption of
    /// the reference mixture changes from the lowest to the highest table
    /// temperature, which keeps the lines that only a hot gas has apart
    /// from those a cold gas absorbs; the table gets `groups × points`
    /// grey gases.
    #[serde(default = "one_group")]
    pub groups: usize,
    /// The reference state (a state name); its pressure is the table's.
    pub reference: String,
    /// The reference temperature (K; default: that of the reference state).
    #[serde(default)]
    pub t0: Option<f64>,
    /// Gas temperatures of the table (K), increasing.
    pub temperatures: Vec<f64>,
    /// Mole fractions of each absorbing species, increasing.
    pub fractions: BTreeMap<String, Vec<f64>>,
    /// File name in the output folder (default `<model>_table.json`).
    #[serde(default)]
    pub file: Option<String>,
}

fn one_group() -> usize {
    1
}

/// How the layers of a slab are correlated on the g axis.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Correlation {
    /// The spectrum of a reference state orders every layer.
    #[default]
    Reference,
    /// The reference spectrum orders the layers and each layer's k is read
    /// from its own k-distribution at its own temperature, which keeps its
    /// emission (Cai & Modest 2014).
    Local,
    /// Every layer is ordered by its own spectrum (rank correlation).
    Rank,
}

/// The g quadrature of the k-distribution methods.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FsckSpec {
    /// Number of g points (even).
    #[serde(default = "g_points")]
    pub points: usize,
    /// Where the two Gauss–Legendre panels meet in g.
    #[serde(default = "g_split")]
    pub split: f64,
    /// The reference state φ₀ (default: the state of the hottest layer).
    #[serde(default)]
    pub reference: Option<String>,
    /// The reference temperature T₀ (K; default: that of φ₀).
    #[serde(default)]
    pub t0: Option<f64>,
    /// `reference` (the spectrum of the reference state orders every layer)
    /// or `rank` (every layer's own spectrum, rank-correlated model of
    /// Solovjov et al. 2017; T₀ is then the fixed blackbody temperature).
    #[serde(default)]
    pub correlation: Correlation,
    /// Number of spectral groups (multi-group FSCK of Zhang & Modest 2003;
    /// 1 = the whole spectrum as one). The grid points are grouped by the
    /// ratio of their absorption coefficient in the hottest and the coldest
    /// layer; every group takes `points` g points.
    #[serde(default = "one_group")]
    pub groups: usize,
}

fn g_points() -> usize {
    32
}
fn g_split() -> f64 {
    0.9
}

/// Tables of k-distributions k(T_p, φ; g) of the states.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct KdistSpec {
    /// Number of g points (even).
    #[serde(default = "g_points")]
    pub points: usize,
    /// Where the two Gauss–Legendre panels meet in g.
    #[serde(default = "g_split")]
    pub split: f64,
    /// Planck temperatures T_p (K); empty: each state at its own
    /// temperature.
    #[serde(default)]
    pub planck_temperatures: Vec<f64>,
}

/// A fit of WSGG coefficients to line-by-line total emissivities.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct WsggSpec {
    /// Temperatures of the table (K).
    pub temperatures: Vec<f64>,
    /// Total pressure (Pa).
    #[serde(default = "atm")]
    pub pressure: f64,
    /// Mole fractions by molecule; the pressure path is that of their sum.
    pub mole_fractions: BTreeMap<String, f64>,
    /// Pressure paths p_a·L (m·atm): `count` values spaced evenly in the
    /// logarithm from `min` to `max`.
    pub paths: PathRange,
    /// Number of grey gases.
    #[serde(default = "gases")]
    pub gases: usize,
    /// Polynomial order of the weights a_j(T).
    #[serde(default = "order")]
    pub order: usize,
    /// Reference temperature of the polynomials (K).
    #[serde(default = "t_ref")]
    pub t_ref: f64,
}

/// Values evenly spaced in the logarithm.
#[derive(Debug, Clone, Copy, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PathRange {
    /// Smallest value.
    pub min: f64,
    /// Largest value.
    pub max: f64,
    /// Number of values (≥ 2).
    pub count: usize,
}

fn gases() -> usize {
    4
}
fn order() -> usize {
    4
}
fn t_ref() -> f64 {
    1200.0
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
    /// k-distribution tables of the states.
    #[serde(default)]
    pub kdist: Option<KdistSpec>,
    /// A WSGG fit.
    #[serde(default)]
    pub wsgg: Option<WsggSpec>,
    /// ALBDF tables of the states (SLW).
    #[serde(default)]
    pub albdf: Option<AlbdfSpec>,
    /// FSCK or SLW look-up tables for the flow solver (RA4).
    #[serde(default)]
    pub table: Vec<TableSpec>,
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
    /// FSCK net flux into the walls (W/m²).
    pub fsck_wall_net: Option<[f64; 2]>,
    /// Relative FSCK error of the wall fluxes against the exact slab.
    pub fsck_wall_error: Option<[f64; 2]>,
    /// Net flux into the walls with the fitted WSGG model (W/m²).
    pub wsgg_wall_net: Option<[f64; 2]>,
    /// SLW net flux into the walls (W/m²).
    pub slw_wall_net: Option<[f64; 2]>,
    /// Relative SLW error of the wall fluxes against the exact slab.
    pub slw_wall_error: Option<[f64; 2]>,
    /// The slab solved with each look-up table of `[[lbl.table]]`.
    pub tables: Vec<TableSlabOut>,
}

/// The slab with one look-up table.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct TableSlabOut {
    /// The table's file name.
    pub table: String,
    /// Net flux into the walls (W/m²).
    pub wall_net: [f64; 2],
    /// Relative error against the exact slab.
    pub wall_error: [f64; 2],
    /// Look-ups outside the table (clamped).
    pub clamped: u64,
}

/// The WSGG fit.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct WsggOut {
    /// Pressure absorption coefficients k_j (1/(m·atm)).
    pub k: Vec<f64>,
    /// Polynomial coefficients `b[j][m]` of a_j(T) in (T/T_ref)^m.
    pub b: Vec<Vec<f64>>,
    /// Reference temperature (K).
    pub t_ref: f64,
    /// Root-mean-square relative error over the table.
    pub rms_error: f64,
    /// Largest relative error over the table.
    pub max_error: f64,
    /// Smallest a_j(T) over the table temperatures.
    pub a_min: f64,
    /// Largest Σ a_j(T) over the table temperatures.
    pub a_sum_max: f64,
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
    /// The WSGG fit.
    pub wsgg: Option<WsggOut>,
    /// The look-up tables written.
    pub tables: Vec<TableOut>,
    /// Files written.
    pub files: Vec<PathBuf>,
    /// Wall time (s).
    pub seconds: f64,
}

/// The look-up table of `[lbl.table]`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct TableOut {
    /// `fsck` or `slw`.
    pub model: String,
    /// The file.
    pub file: PathBuf,
    /// Grey gases (nodes, with the transparent one of SLW).
    pub nodes: usize,
    /// States of the table.
    pub states: usize,
}

/// `radiation.lbl`.
pub struct Lbl;

impl Tool for Lbl {
    const ID: &'static str = "radiation.lbl";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Line-by-line reference of gas radiation (RA3): absorption spectra from a HITRAN/HITEMP line list or an open synthetic list (Voigt profiles on a fine wavenumber grid), the exact line-by-line slab and spectral Monte Carlo in slabs and boxes; from the spectra the FSCK and SLW slabs, k-distribution and ALBDF tables, fitted WSGG coefficients and FSCK/SLW look-up tables for the flow solver; writes `lbl.json` and CSV files.";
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

fn state_of(name: &str, t: f64, p: f64, x: &BTreeMap<String, f64>) -> Result<State> {
    let mut v = Vec::new();
    for (n, f) in x {
        if !(0.0..=1.0).contains(f) {
            return Err(bad(format!(
                "state `{name}`: mole fraction of {n} in [0, 1]"
            )));
        }
        v.push((molecule(n)?, *f));
    }
    if !(t > 0.0 && p > 0.0) {
        return Err(bad(format!("state `{name}`: temperature and pressure > 0")));
    }
    Ok(State {
        temperature: t,
        pressure: p,
        mole_fractions: v,
    })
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
        states.push(state_of(
            &s.name,
            s.temperature,
            s.pressure,
            &s.mole_fractions,
        )?);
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
    if let Some(a) = &l.albdf {
        let r = a.cross_sections;
        if !(r.min > 0.0 && r.max > r.min && r.count >= 2 && r.count <= 10_000) {
            return Err(bad(
                "albdf: cross sections need 0 < min < max and 2 to 10 000 values",
            ));
        }
        let cs: Vec<f64> = (0..r.count)
            .map(|i| r.min * (r.max / r.min).powf(i as f64 / (r.count - 1) as f64))
            .collect();
        let mut csv =
            String::from("state,temperature_K,planck_temperature_K,cross_section_m2_mol,F\n");
        for (i, (s, k)) in l.state.iter().zip(&spectra).enumerate() {
            let tbs = if a.planck_temperatures.is_empty() {
                vec![states[i].temperature]
            } else {
                a.planck_temperatures.clone()
            };
            let n = kdist::molar_density(&states[i]);
            if n <= 0.0 {
                return Err(bad(format!(
                    "albdf: state `{}` has no absorbing gas",
                    s.name
                )));
            }
            for tb in tbs {
                if tb.is_nan() || tb <= 0.0 {
                    return Err(bad("albdf: Planck temperatures > 0"));
                }
                let f = kdist::albdf(k, &grid, tb, n, &cs);
                for (c, fv) in cs.iter().zip(&f) {
                    let _ = writeln!(
                        csv,
                        "{},{},{tb},{c:.6e},{fv:.8e}",
                        s.name, states[i].temperature
                    );
                }
            }
        }
        let p = dir.join("albdf.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        ctx.line(&format!(
            "albdf: {} cross sections per state and Planck temperature",
            cs.len()
        ));
    }
    let mut table_out = Vec::new();
    let mut table_built: Vec<(String, foehncraft_radiation::kdist_table::KdistTable)> = Vec::new();
    for ts in &l.table {
        let r = index(&ts.reference)?;
        let model = match ts.model.as_str() {
            "fsck" => TableModel::Fsck {
                points: ts.points,
                split: ts.split,
            },
            "slw" => TableModel::Slw {
                gases: ts.gases,
                cross_sections: ts.cross_sections,
            },
            m => return Err(bad(format!("table: model `{m}`: fsck or slw"))),
        };
        if ts.fractions.is_empty() || ts.temperatures.is_empty() {
            return Err(bad(
                "table: give temperatures and the mole fractions of a species",
            ));
        }
        let n_states = ts
            .fractions
            .values()
            .fold(ts.temperatures.len(), |n, f| n.saturating_mul(f.len()));
        if n_states > 20_000 {
            return Err(bad(format!("table: {n_states} states, at most 20 000")));
        }
        let mut species = Vec::new();
        for name in ts.fractions.keys() {
            species.push((molecule(name)?, name.clone()));
        }
        let spec = ktable::TableSpec {
            model,
            t0: ts.t0.unwrap_or(states[r].temperature),
            reference: states[r].clone(),
            groups: ts.groups,
            temperatures: ts.temperatures.clone(),
            species,
            fractions: ts.fractions.values().cloned().collect(),
            provenance: format!(
                "radiation.lbl: {} lines, grid {} to {} cm⁻¹ step {} cm⁻¹, {} profile, wing {} cm⁻¹",
                lines.len(),
                grid.start,
                grid.end(),
                grid.step,
                l.profile,
                l.wing
            ),
        };
        let table = ktable::build(&spec, &grid, |st| {
            spectrum::absorption(&lines, st, &q, &grid, &shape)
        })
        .map_err(|e| bad(e.to_string()))?;
        let name = ts
            .file
            .clone()
            .unwrap_or_else(|| format!("{}_table.json", table.model));
        if name.contains('/') || name.contains('\\') || name.starts_with('.') {
            return Err(bad(
                "table: `file` is a plain file name in the output folder",
            ));
        }
        let p = dir.join(&name);
        std::fs::write(&p, table.to_json().map_err(|e| bad(e.to_string()))?)?;
        ctx.line(&format!(
            "table: {} with {} grey gases over {} states into {}",
            table.model,
            table.n(),
            table.n_states(),
            p.display()
        ));
        if table_built.iter().any(|t| t.0 == name) {
            return Err(bad(format!(
                "table: two tables write `{name}`; give `file`"
            )));
        }
        table_out.push(TableOut {
            model: table.model.clone(),
            file: p.clone(),
            nodes: table.n(),
            states: table.n_states(),
        });
        files.push(p);
        table_built.push((name, table));
    }
    let mut wsgg_out = None;
    let mut wsgg_fit_done: Option<wsgg_fit::WsggFit> = None;
    if let Some(w) = &l.wsgg {
        let r = w.paths;
        if !(r.min > 0.0 && r.max > r.min && r.count >= 2 && r.count <= 1000) {
            return Err(bad("wsgg: paths need 0 < min < max and 2 to 1000 values"));
        }
        let paths: Vec<f64> = (0..r.count)
            .map(|i| r.min * (r.max / r.min).powf(i as f64 / (r.count - 1) as f64))
            .collect();
        if w.temperatures.is_empty() || w.temperatures.iter().any(|t| t.is_nan() || *t <= 0.0) {
            return Err(bad("wsgg: temperatures > 0"));
        }
        let xa: f64 = w.mole_fractions.values().sum();
        if !(xa > 0.0 && xa <= 1.0) {
            return Err(bad("wsgg: the mole fractions sum to a value in (0, 1]"));
        }
        let mut ws = Vec::new();
        for &t in &w.temperatures {
            let st = state_of("wsgg", t, w.pressure, &w.mole_fractions)?;
            ws.push(
                spectrum::absorption(&lines, &st, &q, &grid, &shape)
                    .map_err(|e| bad(e.to_string()))?,
            );
        }
        let table =
            wsgg_fit::table_from_spectra(&ws, &grid, &w.temperatures, xa * w.pressure, &paths);
        let f = wsgg_fit::fit(
            &table,
            &FitSettings {
                gases: w.gases,
                order: w.order,
                t_ref: w.t_ref,
                ..FitSettings::default()
            },
        )
        .map_err(|e| bad(e.to_string()))?;
        let mut csv = String::from("gas,k_1_m_atm");
        for m in 0..=w.order {
            let _ = write!(csv, ",b{m}");
        }
        csv.push('\n');
        for (j, (k, b)) in f.k.iter().zip(&f.b).enumerate() {
            let _ = write!(csv, "{},{k:.8e}", j + 1);
            for c in b {
                let _ = write!(csv, ",{c:.8e}");
            }
            csv.push('\n');
        }
        let p = dir.join("wsgg.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        let mut csv = String::from("temperature_K,path_m_atm,emissivity_lbl,emissivity_wsgg\n");
        for (ti, &t) in table.temperatures.iter().enumerate() {
            for (li, &pl) in table.paths.iter().enumerate() {
                let _ = writeln!(
                    csv,
                    "{t},{pl:.6e},{:.6e},{:.6e}",
                    table.eps[ti][li],
                    f.emissivity(t, pl)
                );
            }
        }
        let p = dir.join("wsgg_table.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        ctx.line(&format!(
            "wsgg: {} grey gases, order {}: rms error {:.2} %, largest {:.2} %",
            w.gases,
            w.order,
            100.0 * f.rms_error,
            100.0 * f.max_error
        ));
        wsgg_fit_done = Some(f.clone());
        wsgg_out = Some(WsggOut {
            k: f.k,
            b: f.b,
            t_ref: f.t_ref,
            rms_error: f.rms_error,
            max_error: f.max_error,
            a_min: f.a_min,
            a_sum_max: f.a_sum_max,
        });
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
        let fs = match (&sp.fsck, &ex) {
            (Some(f), Some(_)) => {
                let r = match &f.reference {
                    Some(n) => index(n)?,
                    None => {
                        let hot = (0..slab.temperature.len())
                            .max_by(|&a, &b| slab.temperature[a].total_cmp(&slab.temperature[b]))
                            .unwrap_or(0);
                        slab.spectrum[hot]
                    }
                };
                let t_ref = f.t0.unwrap_or(states[r].temperature);
                let q = quadrature(f.points, f.split)?;
                let extreme = |hot: bool| {
                    let it = 0..slab.temperature.len();
                    let cmp = |a: &usize, b: &usize| {
                        slab.temperature[*a].total_cmp(&slab.temperature[*b])
                    };
                    let j = if hot { it.max_by(cmp) } else { it.min_by(cmp) };
                    slab.spectrum[j.unwrap_or(0)]
                };
                let pts = match f.correlation {
                    _ if f.groups > 1 => {
                        if !(2..=64).contains(&f.groups) || f.correlation == Correlation::Rank {
                            return Err(bad(
                                "slab: fsck groups must be 1 to 64, with correlation `reference` or `local`",
                            ));
                        }
                        let groups = kdist::scaling_groups(
                            &spectra[extreme(true)],
                            &spectra[extreme(false)],
                            &grid,
                            t_ref,
                            f.groups,
                        );
                        kdist::multigroup_slab_points(
                            &slab,
                            &spectra,
                            &grid,
                            &spectra[r],
                            t_ref,
                            &q,
                            &groups,
                            f.correlation == Correlation::Local,
                        )
                    }
                    Correlation::Reference => {
                        kdist::fsck_slab_points(&slab, &spectra, &grid, &spectra[r], t_ref, &q)
                    }
                    Correlation::Local => {
                        kdist::local_slab_points(&slab, &spectra, &grid, &spectra[r], t_ref, &q)
                    }
                    Correlation::Rank => kdist::rank_slab_points(&slab, &spectra, &grid, t_ref, &q),
                };
                ctx.line(&format!(
                    "slab FSCK ({:?}): {} spectral group(s) of {} g points, reference state `{}` at {t_ref} K",
                    f.correlation,
                    f.groups.max(1),
                    q.w.len(),
                    l.state[r].name
                ));
                Some(slab::exact_points(&slab.thickness, &pts).map_err(|e| bad(e.to_string()))?)
            }
            (Some(_), None) => {
                return Err(bad(
                    "slab: the FSCK comparison needs the exact solver (`exact` or `both`)",
                ));
            }
            _ => None,
        };
        let sl = match (&sp.slw, &ex) {
            (Some(w), Some(_)) => {
                let r = match &w.reference {
                    Some(n) => index(n)?,
                    None => {
                        let hot = (0..slab.temperature.len())
                            .max_by(|&a, &b| slab.temperature[a].total_cmp(&slab.temperature[b]))
                            .unwrap_or(0);
                        slab.spectrum[hot]
                    }
                };
                let t_ref = w.t0.unwrap_or(states[r].temperature);
                let [c0, c1] = w.cross_sections;
                let ok = |n: usize| (1..=200).contains(&n);
                if !(ok(w.gases) && w.convergence.iter().all(|&n| ok(n)) && c0 > 0.0 && c1 > c0) {
                    return Err(bad(
                        "slab: slw needs 1 to 200 gases and 0 < cross_sections[0] < cross_sections[1]",
                    ));
                }
                let n_ref = kdist::molar_density(&states[r]);
                let solve = |gases: usize| -> anyhow::Result<(usize, slab::SlabResult)> {
                    let (q, _) =
                        kdist::slw_quadrature(&spectra[r], &grid, t_ref, n_ref, gases, c0, c1);
                    let pts = match w.correlation {
                        Correlation::Reference => {
                            kdist::fsck_slab_points(&slab, &spectra, &grid, &spectra[r], t_ref, &q)
                        }
                        Correlation::Local => {
                            kdist::local_slab_points(&slab, &spectra, &grid, &spectra[r], t_ref, &q)
                        }
                        Correlation::Rank => {
                            kdist::rank_slab_points(&slab, &spectra, &grid, t_ref, &q)
                        }
                    };
                    let res = slab::exact_points(&slab.thickness, &pts)
                        .map_err(|e| bad(e.to_string()))?;
                    Ok((q.w.len(), res))
                };
                let (cells, res) = solve(w.gases)?;
                ctx.line(&format!(
                    "slab SLW ({:?}): {cells} grey gases with weight, reference state `{}` at {t_ref} K",
                    w.correlation,
                    l.state[r].name
                ));
                if !w.convergence.is_empty()
                    && let Some(e) = &ex
                {
                    let mut csv = String::from(
                        "gases,cells,wall_net_0_W_m2,wall_net_1_W_m2,error_0,error_1\n",
                    );
                    for &n in &w.convergence {
                        let (c, rn) = solve(n)?;
                        let _ = writeln!(
                            csv,
                            "{n},{c},{:.8e},{:.8e},{:.6e},{:.6e}",
                            rn.wall_net[0],
                            rn.wall_net[1],
                            rn.wall_net[0] / e.wall_net[0] - 1.0,
                            rn.wall_net[1] / e.wall_net[1] - 1.0
                        );
                    }
                    let p = dir.join("slw_convergence.csv");
                    std::fs::write(&p, csv)?;
                    files.push(p);
                    ctx.line(&format!(
                        "slab SLW: convergence with {} numbers of grey gases",
                        w.convergence.len()
                    ));
                }
                Some(res)
            }
            (Some(_), None) => {
                return Err(bad(
                    "slab: the SLW comparison needs the exact solver (`exact` or `both`)",
                ));
            }
            _ => None,
        };
        let mut tb = Vec::new();
        if ex.is_some() && slab.walls.iter().all(|w| w.emissivity == 1.0) {
            for (name, t) in &table_built {
                let fr: Vec<Vec<f64>> = slab
                    .spectrum
                    .iter()
                    .map(|&k| {
                        t.species
                            .iter()
                            .map(|sp| {
                                let m = molecule(sp).unwrap_or(0);
                                states[k]
                                    .mole_fractions
                                    .iter()
                                    .find(|p| p.0 == m)
                                    .map_or(0.0, |p| p.1)
                            })
                            .collect()
                    })
                    .collect();
                let (pts, clamped) = ktable::slab_points(
                    t,
                    &slab.thickness,
                    &slab.temperature,
                    &fr,
                    [slab.walls[0].temperature, slab.walls[1].temperature],
                );
                let r =
                    slab::exact_points(&slab.thickness, &pts).map_err(|e| bad(e.to_string()))?;
                tb.push((name.clone(), r, clamped));
            }
        }
        let wg = match &wsgg_fit_done {
            Some(f) if slab.walls.iter().all(|w| w.emissivity == 1.0) => {
                let pa: Vec<f64> = slab
                    .spectrum
                    .iter()
                    .map(|&k| {
                        states[k].pressure / spectrum::ATM
                            * states[k].mole_fractions.iter().map(|m| m.1).sum::<f64>()
                    })
                    .collect();
                let pts = wsgg_fit::slab_points(f, &slab, &pa);
                Some(slab::exact_points(&slab.thickness, &pts).map_err(|e| bad(e.to_string()))?)
            }
            _ => None,
        };
        let mut csv = String::from("x_m,thickness_m,temperature_K,state");
        if wg.is_some() {
            csv.push_str(",source_wsgg_W_m3");
        }
        if ex.is_some() {
            csv.push_str(",source_exact_W_m3");
        }
        if fs.is_some() {
            csv.push_str(",source_fsck_W_m3");
        }
        if sl.is_some() {
            csv.push_str(",source_slw_W_m3");
        }
        for (name, _, _) in &tb {
            let stem = name.trim_end_matches(".json");
            let _ = write!(csv, ",source_{stem}_W_m3");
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
            if let Some(w) = &wg {
                let _ = write!(csv, ",{:.6e}", w.source[j]);
            }
            if let Some(e) = &ex {
                let _ = write!(csv, ",{:.6e}", e.source[j]);
            }
            if let Some(f) = &fs {
                let _ = write!(csv, ",{:.6e}", f.source[j]);
            }
            if let Some(f) = &sl {
                let _ = write!(csv, ",{:.6e}", f.source[j]);
            }
            for (_, f, _) in &tb {
                let _ = write!(csv, ",{:.6e}", f.source[j]);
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
        let fsck_err = match (&fs, &ex) {
            (Some(f), Some(e)) => {
                let r = [
                    f.wall_net[0] / e.wall_net[0] - 1.0,
                    f.wall_net[1] / e.wall_net[1] - 1.0,
                ];
                ctx.line(&format!(
                    "slab FSCK: {:.6e}, {:.6e} W/m² ({:+.2} %, {:+.2} % against the exact slab)",
                    f.wall_net[0],
                    f.wall_net[1],
                    100.0 * r[0],
                    100.0 * r[1]
                ));
                Some(r)
            }
            _ => None,
        };
        let slw_err = match (&sl, &ex) {
            (Some(f), Some(e)) => {
                let r = [
                    f.wall_net[0] / e.wall_net[0] - 1.0,
                    f.wall_net[1] / e.wall_net[1] - 1.0,
                ];
                ctx.line(&format!(
                    "slab SLW: {:.6e}, {:.6e} W/m² ({:+.2} %, {:+.2} % against the exact slab)",
                    f.wall_net[0],
                    f.wall_net[1],
                    100.0 * r[0],
                    100.0 * r[1]
                ));
                Some(r)
            }
            _ => None,
        };
        let mut tables_slab = Vec::new();
        if let Some(e) = &ex {
            for (name, f, clamped) in &tb {
                let r = [
                    f.wall_net[0] / e.wall_net[0] - 1.0,
                    f.wall_net[1] / e.wall_net[1] - 1.0,
                ];
                ctx.line(&format!(
                    "slab with {name}: {:.6e}, {:.6e} W/m² ({:+.2} %, {:+.2} % against the exact slab); {clamped} look-ups outside the table",
                    f.wall_net[0],
                    f.wall_net[1],
                    100.0 * r[0],
                    100.0 * r[1]
                ));
                tables_slab.push(TableSlabOut {
                    table: name.clone(),
                    wall_net: f.wall_net,
                    wall_error: r,
                    clamped: *clamped,
                });
            }
        }
        if let (Some(w), Some(e)) = (&wg, &ex) {
            ctx.line(&format!(
                "slab WSGG fit: {:.6e}, {:.6e} W/m² ({:+.2} %, {:+.2} % against the exact slab)",
                w.wall_net[0],
                w.wall_net[1],
                100.0 * (w.wall_net[0] / e.wall_net[0] - 1.0),
                100.0 * (w.wall_net[1] / e.wall_net[1] - 1.0)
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
            fsck_wall_net: fs.as_ref().map(|f| f.wall_net),
            wsgg_wall_net: wg.as_ref().map(|w| w.wall_net),
            slw_wall_net: sl.as_ref().map(|f| f.wall_net),
            slw_wall_error: slw_err,
            fsck_wall_error: fsck_err,
            tables: tables_slab,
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
    if let Some(kd) = &l.kdist {
        let q = quadrature(kd.points, kd.split)?;
        let mut csv = String::from("state,temperature_K,planck_temperature_K,g,weight,k_1_m\n");
        for (i, (s, k)) in l.state.iter().zip(&spectra).enumerate() {
            let tps = if kd.planck_temperatures.is_empty() {
                vec![states[i].temperature]
            } else {
                kd.planck_temperatures.clone()
            };
            for tp in tps {
                if tp.is_nan() || tp <= 0.0 {
                    return Err(bad("kdist: Planck temperatures > 0"));
                }
                let kg = kdist::k_distribution(k, &grid, tp, &q.g);
                for ((g, w), kv) in q.g.iter().zip(&q.w).zip(&kg) {
                    let _ = writeln!(
                        csv,
                        "{},{},{tp},{g:.10e},{w:.10e},{kv:.6e}",
                        s.name, states[i].temperature
                    );
                }
            }
        }
        let p = dir.join("kdist.csv");
        std::fs::write(&p, csv)?;
        files.push(p);
        ctx.line(&format!(
            "kdist: {} g points per state and Planck temperature",
            q.w.len()
        ));
    }
    let out = LblOutput {
        format: "foehncraft.lbl",
        lines: lines.len(),
        unknown_energy: unknown,
        grid_points: grid.n,
        states: out_states,
        slab: slab_out,
        tables: table_out,
        boxed: box_out,
        wsgg: wsgg_out,
        files: files.clone(),
        seconds: t0.elapsed().as_secs_f64(),
    };
    let p = dir.join("lbl.json");
    let mut out = out;
    out.files.push(p.clone());
    std::fs::write(&p, serde_json::to_string_pretty(&out)? + "\n")?;
    Ok(out)
}

fn quadrature(points: usize, split: f64) -> Result<GQuadrature> {
    if !(2..=256).contains(&points) || !points.is_multiple_of(2) || !(split > 0.0 && split < 1.0) {
        return Err(bad(
            "g quadrature: an even number of 2 to 256 points, split in (0, 1)",
        ));
    }
    Ok(GQuadrature::two_panel(points, split))
}

/// Input of `radiation.mie` (fog track C9, D489).
#[derive(Debug, Clone, Default, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MieInput {
    /// The table to write (JSON, format `foehncraft-mie-table-1`).
    pub output: PathBuf,
    /// The refractive index: a CSV file of wavelength (µm), n, k per line
    /// (a header line is skipped); none: liquid water (Hale & Querry 1973).
    #[serde(default)]
    pub index: Option<PathBuf>,
    /// The name of the material in the table (default `water`, or the file
    /// stem of `index`).
    #[serde(default)]
    pub material: Option<String>,
    /// Radii: smallest, largest (m) and points per decade (default 1 nm,
    /// 100 µm, 16).
    #[serde(default)]
    pub radii: Option<(f64, f64, usize)>,
    /// Temperatures: lowest, highest, step (K; default 200, 2500, 50).
    #[serde(default)]
    pub temperatures: Option<(f64, f64, f64)>,
}

/// One radius of [`MieOutput`] at 300 K.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct MiePoint {
    /// Radius (m).
    pub radius: f64,
    /// Planck-mean absorption efficiency at 300 K.
    pub q_abs: f64,
    /// Planck-mean scattering efficiency at 300 K.
    pub q_sca: f64,
    /// Asymmetry factor at 300 K.
    pub g: f64,
    /// Extinction efficiency of green light.
    pub q_ext_visible: f64,
}

/// Output of `radiation.mie`.
#[derive(Debug, Clone, Serialize, JsonSchema)]
pub struct MieOutput {
    /// The table written.
    pub file: PathBuf,
    /// The material.
    pub material: String,
    /// The source of its refractive index.
    pub provenance: String,
    /// Radii of the table.
    pub radii: usize,
    /// Temperatures of the table.
    pub temperatures: usize,
    /// The table at 0.1, 1 and 10 µm and 300 K.
    pub samples: Vec<MiePoint>,
    /// Seconds.
    pub seconds: f64,
}

/// `radiation.mie`.
pub struct Mie;

impl Tool for Mie {
    const ID: &'static str = "radiation.mie";
    const VERSION: u32 = 1;
    const SUMMARY: &'static str = "Lorenz-Mie table of a cloud of spheres for the radiation (fog track C9): per radius and temperature the Planck-mean absorption and scattering efficiencies and the asymmetry factor over 0.2 to 200 µm, and the extinction of green light, from the refractive index of liquid water (Hale & Querry 1973) or of any material given as a CSV of wavelength, n, k; the table `[fog.optics] table` reads.";
    const CATEGORY: Category = Category::Radiation;
    const ACTION: Action = Action::WriteFiles;
    type Input = MieInput;
    type Output = MieOutput;

    fn effects(a: &MieInput, _ctx: &mut Ctx<'_>) -> Result<Effects> {
        Ok(Effects {
            writes: vec![a.output.clone()],
            ..Default::default()
        })
    }

    fn call(a: MieInput, ctx: &mut Ctx<'_>) -> Result<MieOutput> {
        use foehncraft_radiation::mie;
        let t0 = Instant::now();
        ctx.roots.check_write(&a.output)?;
        let (mut radius, mut temperature, wavelengths) = mie::default_grids();
        if let Some((r0, r1, per)) = a.radii {
            if !(r0 > 0.0 && r1 > r0 && per >= 1) {
                return Err(bad(
                    "radii: 0 < smallest < largest and at least 1 per decade",
                ));
            }
            let n = ((r1 / r0).log10() * per as f64).ceil() as usize;
            radius = (0..=n)
                .map(|i| r0 * 10f64.powf(i as f64 / per as f64))
                .collect();
        }
        if let Some((tl, th, dt)) = a.temperatures {
            if !(tl > 0.0 && th >= tl && dt > 0.0) {
                return Err(bad("temperatures: 0 < lowest ≤ highest and step > 0"));
            }
            let n = ((th - tl) / dt).round() as usize;
            temperature = (0..=n).map(|i| tl + dt * i as f64).collect();
        }
        let table = match &a.index {
            None => mie::MieTable::build(
                a.material.as_deref().unwrap_or("water"),
                "Hale & Querry, Appl. Opt. 12 (1973) 555, liquid water at 25 °C",
                mie::water_index,
                radius,
                temperature,
                wavelengths,
            )?,
            Some(p) => {
                ctx.roots.check_read(p, "the refractive index")?;
                let text = std::fs::read_to_string(p)
                    .map_err(|e| bad(format!("cannot read {}: {e}", p.display())))?;
                let mut rows: Vec<(f64, f64, f64)> = Vec::new();
                for (i, line) in text.lines().enumerate() {
                    let v: Vec<&str> = line
                        .split([',', ' ', '\t'])
                        .filter(|x| !x.is_empty())
                        .collect();
                    if v.is_empty() || line.trim_start().starts_with('#') {
                        continue;
                    }
                    let num: Vec<f64> = v.iter().filter_map(|x| x.parse().ok()).collect();
                    if num.len() != 3 {
                        if i == 0 {
                            continue;
                        }
                        return Err(bad(format!(
                            "{} line {}: wavelength (µm), n, k",
                            p.display(),
                            i + 1
                        )));
                    }
                    rows.push((num[0], num[1], num[2]));
                }
                if rows.len() < 2 || !rows.windows(2).all(|w| w[0].0 < w[1].0) || rows[0].0 <= 0.0 {
                    return Err(bad(format!(
                        "{}: at least two rows with ascending wavelengths > 0",
                        p.display()
                    )));
                }
                let name = a.material.clone().unwrap_or_else(|| {
                    p.file_stem()
                        .map_or("material".into(), |s| s.to_string_lossy().into_owned())
                });
                mie::MieTable::build(
                    &name,
                    &format!("refractive index from {}", p.display()),
                    move |l| mie::index_of(&rows, l),
                    radius,
                    temperature,
                    wavelengths,
                )?
            }
        };
        table.write(&a.output)?;
        let samples: Vec<MiePoint> = [1e-7, 1e-6, 1e-5]
            .iter()
            .map(|&r| {
                let (q_abs, q_sca, g) = table.planck(r, 300.0);
                MiePoint {
                    radius: r,
                    q_abs,
                    q_sca,
                    g,
                    q_ext_visible: table.visible(r),
                }
            })
            .collect();
        ctx.line(&format!(
            "Mie table of {} ({}): {} radii, {} temperatures",
            table.material,
            table.provenance,
            table.radius.len(),
            table.temperature.len()
        ));
        for s in &samples {
            ctx.line(&format!(
                "  r {:.1} µm, 300 K: Q_abs {:.4}, Q_sca {:.4}, g {:.3}; green Q_ext {:.4}",
                s.radius * 1e6,
                s.q_abs,
                s.q_sca,
                s.g,
                s.q_ext_visible
            ));
        }
        ctx.line(&format!("wrote {}", a.output.display()));
        Ok(MieOutput {
            file: a.output.clone(),
            material: table.material.clone(),
            provenance: table.provenance.clone(),
            radii: table.radius.len(),
            temperatures: table.temperature.len(),
            samples,
            seconds: t0.elapsed().as_secs_f64(),
        })
    }
}
