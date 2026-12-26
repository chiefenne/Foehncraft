//! The mould of a moulding cycle (step 41, stage P5): the steel behind the
//! cavity walls with its heat capacity, the coolant behind the steel, and
//! the heat account of a cycle.
//!
//! The two-fluid solver knows no solid regions, so the mould is a wall
//! model. Behind every face of the walls named in `[mould] walls` lies a
//! plate of the mould material, `thickness` thick and cut into `layers`
//! layers; heat moves through it only along its normal. Its far side is
//! cooled by the coolant, `coolant_coefficient` (T − `coolant_temperature`).
//!
//! ```text
//! cavity cell | T_b | layer 1 | layer 2 | ... | layer N | coolant
//!       k_f/d      2k/Δ      k/Δ                  1/(Δ/2k + 1/h_c)
//! ```
//!
//! The coupling is staggered and conserves the heat exactly. The energy
//! equation of the cavity sees the wall as a convection condition towards
//! the first layer, 2k/Δ (T_1 − T_b), implicit in its matrix. After every
//! time step the heat flux that this condition took, q = 2k/Δ (T_b − T_1)
//! with the wall temperature T_b of the solve, is the given flux of the
//! plate, which then takes one implicit step. What leaves the cavity is
//! what enters the plate, to round-off; what leaves the plate goes to the
//! coolant. The flux goes to the steel (the side of the large thermal
//! effusivity) and the temperature to the melt, the stable order of a
//! staggered coupling.
//!
//! A run is one cycle: the part is ejected at its end. The next cycle is
//! the next run; `start_from` gives it the plates of the run before
//! (`mould_walls.csv` of its output folder), so that a few cycles warm the
//! mould up to its periodic state.
//!
//! The table `mould.csv` holds the account of every step: the heat that
//! went from the cavity into the mould, from the mould to the coolant,
//! what the mould holds, the heat that came through the gate and the heat
//! that is left in the part, all against the coolant temperature.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::case::FlowCase;
use crate::simplec::Flow;

/// The file of the plate temperatures at the end of a run.
pub const WALLS_FILE: &str = "mould_walls.csv";

/// `[mould]`: the mould behind the cavity walls of a moulding (step 41,
/// P5): plates of the mould material with their heat capacity, cooled by a
/// coolant on their far side.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MouldSection {
    /// The wall boundaries that the mould lies behind. They take no
    /// `[boundary.<name>.energy]` table of their own.
    pub walls: Vec<String>,
    /// The thickness (m) of the mould material between the cavity and the
    /// coolant.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// The number of layers the plate is cut into; default 10.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layers: Option<usize>,
    /// Thermal conductivity (W/(m K)) of the mould material.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    /// Density (kg/m³) of the mould material.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
    /// Specific heat (J/(kg K)) of the mould material.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<f64>,
    /// The temperature of the coolant (K).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coolant_temperature: Option<f64>,
    /// The heat transfer coefficient (W/(m² K)) of the coolant channel
    /// wall.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coolant_coefficient: Option<f64>,
    /// The temperature (K) of the mould at the start; default the coolant
    /// temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub initial: Option<f64>,
    /// The output folder of the cycle before: the mould starts with the
    /// plate temperatures that run ended with (`mould_walls.csv`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub start_from: Option<PathBuf>,
    /// The time (s) between the end of the run before and the start of
    /// this one, in which the mould is open and empty: the plates of
    /// `start_from` lose heat to the coolant alone for that long. Default 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub open_time: Option<f64>,
    /// The temperature (K) below which the part can be ejected: the column
    /// `part_cold_share` of mould.csv is the share of the part below it,
    /// and the log names the time from which `ejection_share` of the part
    /// is.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ejection_temperature: Option<f64>,
    /// The share of the part's volume (0 to 1) that must be below
    /// `ejection_temperature`; default 1, the whole part. A gate that a
    /// hot nozzle keeps warm never cools: a share below 1 leaves it out.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ejection_share: Option<f64>,
}

impl MouldSection {
    /// No `[mould]` table.
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// The checked numbers of `[mould]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plate {
    /// The layers.
    pub layers: usize,
    /// The thickness of a layer (m).
    pub dx: f64,
    /// k (W/(m K)).
    pub k: f64,
    /// ρ c (J/(m³ K)).
    pub rc: f64,
    /// The coolant temperature (K).
    pub coolant: f64,
    /// h_c (W/(m² K)).
    pub h: f64,
    /// The temperature at the start (K).
    pub initial: f64,
}

impl Plate {
    /// The numbers of `s`, checked (MLD001).
    pub fn new(s: &MouldSection) -> Result<Self> {
        let positive = |key: &str, v: Option<f64>| -> Result<f64> {
            let x = v.unwrap_or(f64::NAN);
            crate::need!(x > 0.0 && x.is_finite(), MOULD, "[mould] needs `{key}` > 0");
            Ok(x)
        };
        let layers = s.layers.unwrap_or(10);
        crate::need!(
            (1..=1000).contains(&layers),
            MOULD,
            "[mould] needs 1 to 1000 `layers`"
        );
        let coolant = positive("coolant_temperature", s.coolant_temperature)?;
        Ok(Self {
            layers,
            dx: positive("thickness", s.thickness)? / layers as f64,
            k: positive("conductivity", s.conductivity)?,
            rc: positive("density", s.density)? * positive("specific_heat", s.specific_heat)?,
            coolant,
            h: positive("coolant_coefficient", s.coolant_coefficient)?,
            initial: positive("initial", s.initial.or(Some(coolant)))?,
        })
    }

    /// The conductance (W/(m² K)) between the cavity wall and the middle
    /// of the first layer.
    pub fn surface(&self) -> f64 {
        2.0 * self.k / self.dx
    }

    /// One implicit step `dt` (s) of the layer temperatures `t` (K, the
    /// cavity side first) with the heat flux `q` (W/m²) into the first
    /// layer; returns the heat flux (W/m²) to the coolant.
    pub fn step(&self, t: &mut [f64], q: f64, dt: f64) -> f64 {
        let n = t.len();
        let c = self.rc * self.dx / dt;
        let g = self.k / self.dx;
        let gc = 1.0 / (self.dx / (2.0 * self.k) + 1.0 / self.h);
        // the Thomas algorithm on the rows
        // (c + g_left + g_right) T_j − g_left T_j−1 − g_right T_j+1 = c T_j° + sources
        let mut up = vec![0.0; n];
        let mut rhs = vec![0.0; n];
        for j in 0..n {
            let left = if j > 0 { g } else { 0.0 };
            let right = if j + 1 < n { g } else { gc };
            let mut d = c + left + right;
            let mut b = c * t[j];
            if j == 0 {
                b += q;
            }
            if j + 1 == n {
                b += gc * self.coolant;
            }
            if j > 0 {
                d -= left * up[j - 1];
                b += left * rhs[j - 1];
            }
            up[j] = if j + 1 < n { right / d } else { 0.0 };
            rhs[j] = b / d;
        }
        t[n - 1] = rhs[n - 1];
        for j in (0..n - 1).rev() {
            t[j] = rhs[j] + up[j] * t[j + 1];
        }
        gc * (t[n - 1] - self.coolant)
    }
}

/// The checked `[mould]` of a case, if it has one (MLD001, MLD002).
pub fn plate(case: &FlowCase) -> Result<Option<Plate>> {
    let s = &case.mould;
    if s.is_empty() {
        return Ok(None);
    }
    let plate = Plate::new(s)?;
    crate::need!(!s.walls.is_empty(), MOULD, "[mould] needs `walls`");
    for (i, w) in s.walls.iter().enumerate() {
        crate::need!(
            matches!(
                case.boundary.get(w),
                Some(crate::bc::BoundaryCondition::Wall { .. })
            ),
            MOULD,
            "[mould] walls: `{w}` is no wall boundary of the case"
        );
        crate::need!(
            !s.walls[..i].contains(w),
            MOULD,
            "[mould] walls names `{w}` twice"
        );
    }
    if let Some(t) = s.ejection_temperature {
        crate::need!(
            t > 0.0 && t.is_finite(),
            MOULD,
            "[mould] needs `ejection_temperature` > 0"
        );
    }
    if let Some(x) = s.ejection_share {
        crate::need!(
            x > 0.0 && x <= 1.0 && s.ejection_temperature.is_some(),
            MOULD,
            "[mould] needs `ejection_share` above 0 and at most 1, with `ejection_temperature`"
        );
    }
    if let Some(t) = s.open_time {
        crate::need!(
            t >= 0.0 && t.is_finite(),
            MOULD,
            "[mould] needs `open_time` >= 0"
        );
        crate::need!(
            s.start_from.is_some(),
            MOULD,
            "[mould] open_time is the pause after the run of `start_from`: it needs that key"
        );
    }
    crate::need!(
        case.energy.is_some() && case.time.is_some(),
        MOULD_UNSUPPORTED,
        "[mould] holds and gives heat over a cycle: it needs `[energy]` and `[time]`"
    );
    crate::need!(
        case.run.restart.is_none(),
        MOULD_UNSUPPORTED,
        "[mould] does not work yet with `[run] restart` (the plates are not in the restart \
         file; a new cycle starts with `[mould] start_from`)"
    );
    crate::need!(
        case.energy.as_ref().is_none_or(|e| e.cycle.is_none()) && case.regions.is_empty(),
        MOULD_UNSUPPORTED,
        "[mould] does not work yet with: [energy.cycle], [regions]"
    );
    Ok(Some(plate))
}

/// Gives the walls of `[mould]` their thermal condition: convection towards
/// the first layer of the plate. A wall with a table of its own is refused
/// (MLD001); a `[mould]` with a mistake is left to [`plate`].
pub(crate) fn declare(case: &mut FlowCase) -> Result<()> {
    if case.mould.is_empty() || case.energy.is_none() {
        return Ok(());
    }
    let Ok(plate) = Plate::new(&case.mould) else {
        return Ok(());
    };
    for w in case.mould.walls.clone() {
        // a name that is no wall is the mistake that `plate` names
        if !matches!(
            case.boundary.get(&w),
            Some(crate::bc::BoundaryCondition::Wall { .. })
        ) {
            continue;
        }
        crate::need!(
            !case.boundary_energy.contains_key(&w),
            MOULD,
            "[boundary.{w}.energy]: the wall is in `[mould] walls`, which gives it its thermal \
             condition"
        );
        case.boundary_energy.insert(
            w,
            crate::energy::EnergyBoundary {
                heat_transfer_coefficient: Some(crate::expr::Scalar::Number(plate.surface())),
                ambient_temperature: Some(crate::expr::Scalar::Number(plate.initial)),
                ..Default::default()
            },
        );
    }
    Ok(())
}

/// The account of the mould of a run (J, against the coolant temperature).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Account {
    /// From the cavity into the mould since the start.
    pub mould_heat: f64,
    /// From the mould to the coolant since the start.
    pub coolant_heat: f64,
    /// What the mould holds.
    pub stored: f64,
    /// What came in through the open boundaries since the start.
    pub gate_heat: f64,
    /// What the part holds (the phase of the melt; with the heat its
    /// crystals have not set free yet).
    pub part_heat: f64,
    /// What the volume held that the melt gave up since the start as it
    /// shrank and gave way to the pressure. The energy equation carries
    /// the heat by volume, with the constant `density` of the phase: the
    /// heat of that volume leaves its books, and the melt that the
    /// holding pressure pushes in to make it up brings its heat anew.
    pub shrinkage_heat: f64,
    /// The volume of the part (m³).
    pub part_volume: f64,
    /// The mean temperature of the part (K).
    pub part_mean: f64,
    /// The hottest place of the part (K).
    pub part_max: f64,
    /// The share of the part's volume below the ejection temperature (1
    /// without one).
    pub part_cold: f64,
}

/// The mould of a run.
pub struct Mould {
    plate: Plate,
    /// The walls: name, and their faces as positions in `faces`.
    walls: Vec<(String, std::ops::Range<usize>)>,
    /// Boundary face (counted from the first boundary face) of every face.
    faces: Vec<usize>,
    /// The area of every face (m²).
    area: Vec<f64>,
    /// The centre of every face (m).
    centre: Vec<[f64; 3]>,
    /// The layer temperatures of every face (K), `layers` per face.
    t: Vec<f64>,
    /// Per wall of the last step: the heat flow from the cavity and to the
    /// coolant (W).
    rates: Vec<[f64; 2]>,
    /// The open boundary faces (all faces that are no wall): face,
    /// boundary face, the cell behind it and the face area over the
    /// distance of the cell from the face (m).
    open: Vec<(usize, usize, usize, f64)>,
    /// The phase of the part, its ρ c (J/(m³ K)).
    part: (usize, f64),
    account: Account,
    /// The time at which the part fell below the ejection temperature.
    ejectable: Option<f64>,
    eject_below: Option<f64>,
    eject_share: f64,
}

impl Mould {
    /// The head of `mould.csv`.
    pub fn csv_head(&self) -> String {
        let mut h = String::from("step,time");
        for (name, _) in &self.walls {
            let _ = write!(h, ",{name}_surface_T,{name}_heat,{name}_coolant_heat");
        }
        h.push_str(
            ",mould_heat,coolant_heat,mould_stored,gate_heat,part_heat,shrinkage_heat,part_volume,\
             part_mean_T,part_max_T,part_cold_share",
        );
        h
    }

    /// The row of the step `n` at `time`.
    pub fn csv_row(&self, n: usize, time: f64) -> String {
        let mut row = format!("{n},{time:e}");
        for (k, (_, faces)) in self.walls.iter().enumerate() {
            let (mut sum, mut area) = (0.0, 0.0);
            for i in faces.clone() {
                sum += self.surface_temperature(i) * self.area[i];
                area += self.area[i];
            }
            let _ = write!(
                row,
                ",{:e},{:e},{:e}",
                sum / area.max(f64::MIN_POSITIVE),
                self.rates[k][0],
                self.rates[k][1]
            );
        }
        let a = &self.account;
        let _ = write!(
            row,
            ",{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{:e}",
            a.mould_heat,
            a.coolant_heat,
            a.stored,
            a.gate_heat,
            a.part_heat,
            a.shrinkage_heat,
            a.part_volume,
            a.part_mean,
            a.part_max,
            a.part_cold
        );
        row
    }

    /// The account of the run so far.
    pub fn account(&self) -> Account {
        self.account
    }

    /// The time (s) at which the hottest place of the part fell below the
    /// ejection temperature, if it did.
    pub fn ejectable(&self) -> Option<f64> {
        self.ejectable
    }

    /// The account of the run in a line for the log.
    pub fn summary(&self) -> String {
        let a = &self.account;
        let mut text = format!(
            "mould: {:.4e} J from the cavity, {:.4e} J to the coolant, {:.4e} J held above the \
             coolant temperature; the part holds {:.4e} J, its hottest place {:.2} K",
            a.mould_heat, a.coolant_heat, a.stored, a.part_heat, a.part_max
        );
        if let Some(limit) = self.eject_below {
            match self.ejectable {
                Some(t) => {
                    let _ = write!(
                        text,
                        "; {:.4} of it below the ejection temperature {limit} K from {t:.4} s",
                        self.eject_share
                    );
                }
                None => {
                    let _ = write!(
                        text,
                        "; {:.4} of it below the ejection temperature {limit} K at the end, {:.4} \
                         asked",
                        a.part_cold, self.eject_share
                    );
                }
            }
        }
        text
    }

    /// The temperature (K) of the cavity side of the plate behind face
    /// `i`: that of its first layer (half a layer behind the wall).
    fn surface_temperature(&self, i: usize) -> f64 {
        self.t[i * self.plate.layers]
    }

    fn stored(&self) -> f64 {
        let (n, p) = (self.plate.layers, &self.plate);
        (self.area.iter().enumerate())
            .map(|(i, a)| {
                let sum: f64 = self.t[i * n..(i + 1) * n]
                    .iter()
                    .map(|t| t - p.coolant)
                    .sum();
                a * p.rc * p.dx * sum
            })
            .sum()
    }

    /// Writes the plate temperatures into `mould_walls.csv` of `out`.
    pub fn save(&self, out: &Path) -> Result<()> {
        let n = self.plate.layers;
        let mut text = String::from(
            "# foehncraft mould walls 1: wall, face, x, y, z of the face centre (m), layer temperatures (K) from the cavity to the coolant\n",
        );
        for (name, faces) in &self.walls {
            for (k, i) in faces.clone().enumerate() {
                let [x, y, z] = self.centre[i];
                let _ = write!(text, "{name},{k},{x:e},{y:e},{z:e}");
                for t in &self.t[i * n..(i + 1) * n] {
                    let _ = write!(text, ",{t:e}");
                }
                text.push('\n');
            }
        }
        std::fs::write(out.join(WALLS_FILE), text)?;
        Ok(())
    }

    /// Takes the plate temperatures of the file `mould_walls.csv` in
    /// `folder` (MLD003 when it does not fit).
    fn load(&mut self, folder: &Path) -> Result<()> {
        let path = folder.join(WALLS_FILE);
        let misfit = |msg: String| {
            crate::diag::err(
                crate::diag::Diagnostic::new(
                    crate::diag::MOULD_START,
                    format!("[mould] start_from: {}: {msg}", path.display()),
                )
                .key("mould.start_from"),
            )
        };
        let text = std::fs::read_to_string(&path).map_err(|e| misfit(e.to_string()))?;
        let n = self.plate.layers;
        let mut seen = vec![false; self.faces.len()];
        for line in text
            .lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty())
        {
            let mut parts = line.split(',');
            let (Some(name), Some(k)) = (parts.next(), parts.next()) else {
                return Err(misfit(format!("the line `{line}` has no wall and face")));
            };
            let Some((_, faces)) = self.walls.iter().find(|(w, _)| w == name) else {
                return Err(misfit(format!(
                    "the wall `{name}` is not in `[mould] walls`"
                )));
            };
            let k: usize = k
                .parse()
                .map_err(|_| misfit(format!("`{k}` is no face number")))?;
            let Some(i) = faces.clone().nth(k) else {
                return Err(misfit(format!(
                    "the wall `{name}` has {} faces here, the file names face {k}",
                    faces.len()
                )));
            };
            let values: Vec<f64> = parts
                .skip(3)
                .map(|v| v.parse::<f64>())
                .collect::<std::result::Result<_, _>>()
                .map_err(|_| misfit(format!("the line `{line}` holds no numbers")))?;
            if values.len() != n || values.iter().any(|t| !(t.is_finite() && *t > 0.0)) {
                return Err(misfit(format!(
                    "face {k} of `{name}` has {} layer temperatures, the case has {n} layers",
                    values.len()
                )));
            }
            self.t[i * n..(i + 1) * n].copy_from_slice(&values);
            seen[i] = true;
        }
        if let Some(i) = seen.iter().position(|s| !s) {
            let (name, faces) = self
                .walls
                .iter()
                .find(|(_, f)| f.contains(&i))
                .map_or(("?", 0), |(w, f)| (w.as_str(), f.len()));
            return Err(misfit(format!(
                "it does not hold all {faces} faces of the wall `{name}`"
            )));
        }
        Ok(())
    }
}

/// Gives `fl` the mould of the case (nothing without one). `dir` is the
/// folder of the case file, against which `start_from` is read.
pub fn attach(fl: &mut Flow, case: &FlowCase, mesh: &foehncraft_mesh::Mesh) -> Result<()> {
    let Some(plate) = plate(case)? else {
        return Ok(());
    };
    crate::need!(
        fl.dev.comm().is_none() && fl.vof.is_some(),
        MOULD_UNSUPPORTED,
        "[mould] needs a filling ([vof] with the melt as a phase) and does not work yet with \
         several ranks"
    );
    let d = &fl.disc;
    let ni = d.n_interior;
    let size = |f: usize| {
        let a = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
        (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
    };
    let (mut walls, mut faces, mut area) = (Vec::new(), Vec::new(), Vec::new());
    let mut centre = Vec::new();
    for w in &case.mould.walls {
        let Some(b) = mesh.boundaries.iter().find(|b| &b.name == w) else {
            crate::need!(
                false,
                MOULD,
                "[mould] walls: the mesh has no boundary `{w}`"
            );
            continue;
        };
        let first = faces.len();
        for f in b.start..b.start + b.len {
            faces.push(f - ni);
            area.push(size(f));
            centre.push([
                d.face_centroid.x[f],
                d.face_centroid.y[f],
                d.face_centroid.z[f],
            ]);
        }
        walls.push((w.clone(), first..faces.len()));
    }
    let open = (mesh.boundaries.iter())
        .filter(|b| {
            !matches!(
                case.boundary.get(&b.name),
                Some(
                    crate::bc::BoundaryCondition::Wall { .. }
                        | crate::bc::BoundaryCondition::SlipWall
                        | crate::bc::BoundaryCondition::Symmetry
                        | crate::bc::BoundaryCondition::Wedge
                        | crate::bc::BoundaryCondition::Periodic { .. }
                )
            )
        })
        .flat_map(|b| b.start..b.start + b.len)
        .map(|f| {
            let c = d.owner[f] as usize;
            let a = size(f);
            // the distance of the cell from the face along its normal
            let reach = ((d.face_centroid.x[f] - d.cell_centroid.x[c]) * d.face_area.x[f]
                + (d.face_centroid.y[f] - d.cell_centroid.y[c]) * d.face_area.y[f]
                + (d.face_centroid.z[f] - d.cell_centroid.z[c]) * d.face_area.z[f])
                / a;
            (f, f - ni, c, a / reach.abs().max(f64::MIN_POSITIVE))
        })
        .collect();
    // the part: the phase with a viscosity law, else the first
    let phase = crate::rheology::phase(case).map_or(0, |(i, _)| i);
    let p = &case.vof.phase[phase];
    let mut m = Mould {
        plate,
        t: vec![plate.initial; faces.len() * plate.layers],
        rates: vec![[0.0; 2]; walls.len()],
        walls,
        faces,
        area,
        centre,
        open,
        part: (phase, p.density * p.specific_heat.unwrap_or(0.0)),
        account: Account::default(),
        ejectable: None,
        eject_below: case.mould.ejection_temperature,
        eject_share: case.mould.ejection_share.unwrap_or(1.0),
    };
    if let Some(folder) = &case.mould.start_from {
        m.load(folder)?;
        // the pause with the mould open: no heat from the cavity side
        let pause = case.mould.open_time.unwrap_or(0.0);
        if pause > 0.0 {
            let (n, steps) = (plate.layers, 50);
            for (_, faces) in &m.walls {
                for i in faces.clone() {
                    for _ in 0..steps {
                        let out =
                            plate.step(&mut m.t[i * n..(i + 1) * n], 0.0, pause / steps as f64);
                        m.account.coolant_heat += out * m.area[i] * pause / steps as f64;
                    }
                }
            }
        }
    }
    m.account.stored = m.stored();
    fl.mould = Some(Box::new(m));
    // the walls see the plates they start with
    advance(fl, 0.0, 0.0)
}

/// Books the time step `dt` (s) that ended at `time`: the heat the cavity
/// gave to the walls goes into the plates, the plates take their step, and
/// the walls get the new temperature of their first layers. `dt` = 0 only
/// sets the walls and the state of the part.
pub fn advance(fl: &mut Flow, dt: f64, time: f64) -> Result<()> {
    let Some(mut m) = fl.mould.take() else {
        return Ok(());
    };
    crate::crystallisation::refresh_fields(fl)?;
    let out = book(fl, &mut m, dt, time);
    fl.mould = Some(m);
    out
}

fn book(fl: &mut Flow, m: &mut Mould, dt: f64, time: f64) -> Result<()> {
    let (Some(sc), Some(v)) = (fl.scalars.as_mut(), fl.vof.as_deref()) else {
        return Ok(());
    };
    let dev = fl.dev.as_mut();
    let Some(tb) = sc.energy_boundary_temperature(dev)? else {
        return Ok(());
    };
    let t = sc.energy_temperature(dev)?;
    let (n, p) = (m.plate.layers, m.plate);
    let hs = p.surface();
    if dt > 0.0 {
        for (k, (_, faces)) in m.walls.iter().enumerate() {
            let (mut taken, mut given) = (0.0, 0.0);
            for i in faces.clone() {
                let layers = &mut m.t[i * n..(i + 1) * n];
                // what the convection condition of the solve took
                let q = hs * (tb[m.faces[i]] - layers[0]);
                let out = p.step(layers, q, dt);
                taken += q * m.area[i];
                given += out * m.area[i];
            }
            m.rates[k] = [taken, given];
            m.account.mould_heat += taken * dt;
            m.account.coolant_heat += given * dt;
        }
        // the heat that came through the open boundaries: the enthalpy of
        // what flows, ṁ c_p (T_b − T_c), with the heat that the crystals
        // of the melt can still set free, and the conduction k (T_b − T_P)
        if !m.open.is_empty()
            && let Some((cp, k)) = v.thermal
        {
            // the fluxes that the energy equation took
            let flux = dev.download(v.m_moved.unwrap_or(fl.f.mass_flux))?;
            // (melt that is pushed back out leaves with the temperature that
            // the scheme carries out of its cell)
            let back = sc.energy_outflow(dev)?;
            let (xf, xc) = (&fl.disc.face_centroid, &fl.disc.cell_centroid);
            let carried = |f: usize, fb: usize, c: usize| match &back {
                Some(w) if flux[f] > 0.0 => {
                    let r = [xf.x[f] - xc.x[c], xf.y[f] - xc.y[c], xf.z[f] - xc.z[c]];
                    w.along(r, c, t[c], tb[fb])
                }
                _ => tb[fb],
            };
            let latent = fl.crystallisation.as_deref();
            let melt = |a: f64| if m.part.0 == 0 { a } else { 1.0 - a };
            let gate: f64 = (m.open.iter())
                .map(|&(f, fb, c, reach)| {
                    let a = v.alpha_face[f];
                    let volume = -flux[f] / v.rho_face[f];
                    let rc = a * v.rho[0] * cp[0] + (1.0 - a) * v.rho[1] * cp[1];
                    // melt that comes in has no crystals yet
                    let left = latent.map_or(0.0, |l| {
                        l.latent_left(if volume > 0.0 { usize::MAX } else { c })
                    });
                    let ac = v.alpha_host[c];
                    let kc = 1.0 / (ac / k[0] + (1.0 - ac) / k[1]);
                    volume * (rc * (carried(f, fb, c) - p.coolant) + melt(a) * left)
                        + kc * reach * (tb[fb] - t[c])
                })
                .sum();
            m.account.gate_heat += gate * dt;
        }
    }
    m.account.stored = m.stored();
    // the walls of the next solve
    let set: Vec<(usize, f64, f64)> = (m.faces.iter().enumerate())
        .map(|(i, &fb)| (fb, hs, m.t[i * n]))
        .collect();
    sc.set_energy_convection(&set);
    // the part
    let (phase, rc) = m.part;
    let latent = fl.crystallisation.as_deref();
    let (mut heat, mut volume, mut sum, mut top) = (0.0, 0.0, 0.0, f64::NEG_INFINITY);
    let (mut cold, mut given_up) = (0.0, 0.0);
    for (c, vol) in v.volume.iter().enumerate() {
        let a = v.alpha_host.get(c).copied().unwrap_or(0.0);
        let a = if phase == 0 { a } else { 1.0 - a };
        if a <= 0.0 {
            continue;
        }
        let left = latent.map_or(0.0, |l| l.latent_left(c));
        heat += a * vol * (rc * (t[c] - p.coolant) + left);
        // the rate holds the share of the phase in the cell already
        given_up += v.shrink_rate(c) * vol * (rc * (t[c] - p.coolant) + left);
        volume += a * vol;
        sum += a * vol * t[c];
        if m.eject_below.is_none_or(|limit| t[c] < limit) {
            cold += a * vol;
        }
        if a >= 0.5 {
            top = top.max(t[c]);
        }
    }
    m.account.part_heat = heat;
    m.account.shrinkage_heat += given_up * dt;
    m.account.part_volume = volume;
    m.account.part_mean = if volume > 0.0 { sum / volume } else { f64::NAN };
    m.account.part_max = if top.is_finite() { top } else { f64::NAN };
    m.account.part_cold = if volume > 0.0 { cold / volume } else { 0.0 };
    if m.eject_below.is_some() {
        // a share of 1 asks for every cell: round-off of the sums aside
        if volume > 0.0 && m.account.part_cold >= m.eject_share - 1e-12 {
            m.ejectable.get_or_insert(time);
        } else {
            m.ejectable = None;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn steel() -> Plate {
        Plate {
            layers: 8,
            dx: 0.01 / 8.0,
            k: 30.0,
            rc: 7800.0 * 460.0,
            coolant: 300.0,
            h: 5000.0,
            initial: 300.0,
        }
    }

    #[test]
    fn a_plate_under_a_steady_flux_ends_on_the_line_of_its_resistances() {
        let p = steel();
        let mut t = vec![300.0; 8];
        let q = 2.0e4;
        let mut out = 0.0;
        for _ in 0..4000 {
            out = p.step(&mut t, q, 0.1);
        }
        assert!((out / q - 1.0).abs() < 1e-9, "{out}");
        // the last layer: half a layer and the film above the coolant; a
        // layer more per layer towards the cavity
        for (j, t) in t.iter().rev().enumerate() {
            let exact = 300.0 + q * (1.0 / p.h + (j as f64 + 0.5) * p.dx / p.k);
            assert!((t - exact).abs() < 1e-7, "{j}: {t} vs {exact}");
        }
        // the wall itself: the whole plate and the film
        let wall = t[0] + q / p.surface();
        assert!((wall - (300.0 + q * (1.0 / p.h + 0.01 / p.k))).abs() < 1e-7);
    }

    #[test]
    fn a_step_of_the_plate_keeps_the_heat() {
        let p = steel();
        let mut t: Vec<f64> = (0..8).map(|j| 350.0 - 3.0 * f64::from(j)).collect();
        let content = |t: &[f64]| p.rc * p.dx * t.iter().sum::<f64>();
        let (before, q, dt) = (content(&t), -1.5e4, 0.37);
        let out = p.step(&mut t, q, dt);
        let change = content(&t) - before;
        assert!(
            (change - (q - out) * dt).abs() < 1e-6 * change.abs(),
            "{change}"
        );
    }

    #[test]
    fn a_mould_table_refuses_what_it_does_not_have() {
        let good = MouldSection {
            walls: vec!["ymin".into()],
            thickness: Some(0.01),
            conductivity: Some(30.0),
            density: Some(7800.0),
            specific_heat: Some(460.0),
            coolant_temperature: Some(300.0),
            coolant_coefficient: Some(5000.0),
            ..Default::default()
        };
        let p = Plate::new(&good).unwrap();
        assert_eq!(p.layers, 10);
        assert!((p.initial - 300.0).abs() < 1e-12 && (p.surface() - 6.0e4).abs() < 1e-6);
        for bad in [
            MouldSection {
                thickness: None,
                ..good.clone()
            },
            MouldSection {
                layers: Some(0),
                ..good.clone()
            },
            MouldSection {
                coolant_coefficient: Some(-1.0),
                ..good.clone()
            },
        ] {
            let e = Plate::new(&bad).unwrap_err();
            assert_eq!(crate::diag::of_error(&e).code, "MLD001", "{e:#}");
        }
    }
}
