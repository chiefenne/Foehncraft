//! Wall-modelled large-eddy simulation (step 37, LES5, D484):
//! `[les.wall_model]`.
//!
//! ```toml
//! [les.wall_model]
//! boundaries = ["ymin", "ymax"]   # default: every wall
//! exchange_layer = 3              # the cell layer of the exchange point
//! time_filter = 0.0               # s; 0: none
//! tssc = false                    # total-shear-stress-conserved correction
//! tssc_average = 5.0              # s; the time scale of its averages
//! ```
//!
//! On a mesh that does not resolve the viscous wall layer the wall stress
//! comes from the equilibrium wall model of
//! [`foehncraft_kernels::turb::wall_model`]: for each wall face the
//! column of cells along the wall normal is walked out to the
//! `exchange_layer`-th cell (on hex meshes: across the face opposite to
//! the one it came in through); the tangential velocity there, relative to
//! the wall, and its distance h from the wall give u_τ. The wall stress
//! ρ u_τ² enters the momentum rows as the wall-face viscosity
//! μ_w = ρ u_τ² d_n/|u_t,P| of the wall cell (d_n its normal distance,
//! u_t,P its tangential velocity), so the stress points against the
//! velocity of the wall cell. An exchange point above the wall cell
//! (Kawai & Larsson, Phys. Fluids 24, 015105 (2012)) keeps the model away
//! from the under-resolved first cells that cause the log-layer mismatch.
//!
//! `time_filter` T > 0 passes the exchange velocity through the
//! exponential filter ũ ← (1 − ε) ũ + ε u, ε = Δt/T, once per step (Yang,
//! Park & Moin, Phys. Rev. Fluids 2, 104601 (2017): the filter
//! decorrelates the model input from the wall cell).
//!
//! `tssc = true` adds the total-shear-stress-conserved correction after
//! Liu, Xu & Huang (arXiv 2411.12402, 2024): in the cells of the column
//! from the wall cell to the exchange layer the subgrid viscosity is set so
//! that the mean total stress (ν + ν_sgs) d⟨U⟩/dy − ⟨u'v'⟩ follows its
//! linear course τ(y). The paper averages over the homogeneous directions
//! and writes τ = τ_w (1 − y/δ) for a channel; our form averages each
//! column in time (exponential running means with the time scale
//! `tssc_average`), and τ(y) runs linearly from the mean wall stress
//! ⟨u_τ²⟩ to the total stress of the LES in the cell above the exchange
//! layer, so no channel half-height and no pressure gradient are needed.
//! U is the component along the mean tangential velocity at the exchange
//! point, y the distance from the wall; the viscosity is held between 0 and
//! the mixing-length value κ ⟨u_τ⟩ y.
//!
//! The energy equation and the passive scalars (the thermal wall model,
//! D172/D173 on L41) take the wall flux from the same exchange point: with
//! the u_τ of the wall stress, h⁺ = h u_τ/ν and the `wall_function` of the
//! scalar (`kader`, `jayatilleke`, `integrated` …),
//! q_w = h_e (T_w − T_e), h_e = ρ c_p u_τ/T⁺(h⁺, Pr). The flux enters the
//! wall face of the wall cell as its conductivity, k_w = q_w d_n/(T_w − T_P)
//! = h_e d_n r with r = (T_w − T_e)/(T_w − T_P), so that the face flux,
//! the energy ledger and the wall values carry the modelled flux. r is held
//! within a factor of [`HEAT_RATIO_BAND`] of the ratio of the equilibrium
//! profile, T⁺(h⁺)/T⁺(y⁺_P), which it is where the resolved profile
//! follows the wall law; a heat-flux wall takes the equilibrium ratio (its
//! flux is given, the conductivity only gives its wall temperature).
//!
//! On ranks (LES6) the columns may cross the cuts: every rank builds the
//! columns of all wall faces from the whole mesh, gathers the values of
//! their cells from the ranks that own them ([`crate::les::Gather`]),
//! updates every column as one rank does ([`WallModel::compact`] numbers
//! the column cells) and keeps its own wall faces and cells, so the
//! filter and TSSC state and the results are bitwise those of one rank.

use crate::case::FlowCase;
use crate::diag::{self, Diagnostic};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;
use foehncraft_kernels::turb::wall_model as wm;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

/// `[les.wall_model]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct WallModelSection {
    /// The walls of the model (default: every wall).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<String>,
    /// The cell layer of the exchange point, from 1 (the wall cell).
    #[serde(default = "default_layer")]
    pub exchange_layer: usize,
    /// The time scale of the filter of the exchange velocity (s); 0: none.
    #[serde(default)]
    pub time_filter: f64,
    /// The total-shear-stress-conserved correction of the subgrid
    /// viscosity below the exchange point.
    #[serde(default)]
    pub tssc: bool,
    /// The time scale of the running averages of the correction (s;
    /// default: 100 time steps).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tssc_average: Option<f64>,
}

fn default_layer() -> usize {
    3
}

fn bad(key: &str, msg: impl Into<String>) -> anyhow::Error {
    diag::err(Diagnostic::new(diag::LES_INPUT, msg).key(key))
}

/// Checks `[les.wall_model]` without the mesh.
pub fn validate(case: &FlowCase, w: &WallModelSection) -> Result<()> {
    if w.exchange_layer == 0 || w.exchange_layer > 20 {
        return Err(bad(
            "les.wall_model.exchange_layer",
            "must be 1 to 20 (the wall cell is 1)",
        ));
    }
    if !(w.time_filter >= 0.0 && w.time_filter.is_finite()) {
        return Err(bad("les.wall_model.time_filter", "must be a time ≥ 0 (s)"));
    }
    if let Some(t) = w.tssc_average
        && !(t > 0.0 && t.is_finite())
    {
        return Err(bad("les.wall_model.tssc_average", "must be a time > 0 (s)"));
    }
    for b in &w.boundaries {
        match case.boundary.get(b) {
            Some(crate::bc::BoundaryCondition::Wall { .. }) => {}
            _ => {
                return Err(bad(
                    "les.wall_model.boundaries",
                    format!("`{b}` is not a wall boundary"),
                ));
            }
        }
    }
    Ok(())
}

/// One wall face and its column of cells.
#[derive(Debug, Clone)]
struct Column {
    face: usize,
    /// The inward unit normal.
    normal: [f64; 3],
    /// The cells from the wall cell outward (exchange layer, and one more
    /// with `tssc`).
    cells: Vec<usize>,
    /// Their distances from the wall plane.
    dist: Vec<f64>,
    /// |S_f| of the wall face.
    area: f64,
}

/// The time-filtered and averaged state of a column.
#[derive(Debug, Clone, Default)]
struct ColumnState {
    /// The filtered exchange velocity (tangential, relative to the wall).
    filtered: Option<[f64; 3]>,
    /// ⟨u_τ²⟩ and ⟨u_τ⟩.
    tau: f64,
    u_tau: f64,
    /// ⟨u⟩ and ⟨u_i u_j⟩ (xx yy zz xy xz yz) per column cell, and ⟨ν_sgs⟩.
    mean: Vec<[f64; 3]>,
    product: Vec<[f64; 6]>,
    nu_sgs: Vec<f64>,
    /// The averaged time (s).
    time: f64,
}

/// The wall model of a flow solver.
#[derive(Debug, Clone)]
pub struct WallModel {
    section: WallModelSection,
    columns: Vec<Column>,
    state: Vec<ColumnState>,
    /// The step of the last update of the state.
    step: Option<usize>,
    /// The u_τ of every column at the last outer iteration.
    pub u_tau: Vec<f64>,
    /// The kinematic viscosity of the wall cell of every column at the
    /// last outer iteration.
    nu_w: Vec<f64>,
    /// The columns on the device (GPU plan G6), from the first
    /// [`WallModel::update_on_device`].
    device: Option<OnDevice>,
    /// See [`WallModel::runs_on_device`].
    device_fit: bool,
}

/// The host's side of the columns on the device: the state of the time
/// filter and of the averages lives in device buffers, the host keeps what
/// every column shares.
#[derive(Debug, Clone, Default)]
struct OnDevice {
    /// The first slot of each column and the cell of each slot.
    ptr: Vec<u32>,
    cells: Vec<u32>,
    /// The density and the kinematic viscosity per slot as uploaded.
    rho: Vec<f64>,
    nu: Vec<f64>,
    /// An update has run (the time filter has its start value).
    started: bool,
    /// The averaged time of TSSC (s), the same for every column.
    time: f64,
}

/// The ratio r of the thermal wall model is held within this factor of the
/// ratio of the equilibrium profile (module documentation).
pub const HEAT_RATIO_BAND: f64 = 4.0;

/// One wall face of the wall model as the scalar equations see it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatFace {
    /// The wall face (global face index).
    pub face: usize,
    /// The wall cell.
    pub wall_cell: usize,
    /// The cell of the exchange point.
    pub exchange_cell: usize,
    /// The distances of the wall cell and of the exchange point from the
    /// wall (m).
    pub y_wall: f64,
    /// See [`Self::y_wall`].
    pub h: f64,
    /// u_τ of the wall stress (m/s).
    pub u_tau: f64,
    /// ν of the wall cell (m²/s).
    pub nu: f64,
}

/// The conductivity factor r h⁺/T⁺(h⁺) of a wall face of the thermal wall
/// model (the wall conductivity is k_w = μ c_p (d_n/y_e) r h⁺/T⁺(h⁺) with
/// μ c_p the laminar value): `t_plus` the thermal law T⁺(y⁺) of the scalar,
/// `wall`, `cell` and `exchange` the values of the scalar at the wall, in
/// the wall cell and at the exchange point; `flux_wall`: a heat-flux wall
/// (the equilibrium ratio).
pub fn heat_ratio(
    hf: &HeatFace,
    t_plus: impl Fn(f64) -> f64,
    wall: f64,
    cell: f64,
    exchange: f64,
    flux_wall: bool,
) -> f64 {
    if !(hf.u_tau > 0.0 && hf.nu > 0.0 && hf.h > 0.0) {
        return f64::NAN;
    }
    let hp = hf.h * hf.u_tau / hf.nu;
    let yp = hf.y_wall * hf.u_tau / hf.nu;
    let te = t_plus(hp);
    let t1 = t_plus(yp);
    if !(te > 0.0 && t1 > 0.0) {
        return f64::NAN;
    }
    let model = te / t1;
    let r = if flux_wall {
        model
    } else {
        let r = (wall - exchange) / (wall - cell);
        if r.is_finite() {
            r.clamp(model / HEAT_RATIO_BAND, model * HEAT_RATIO_BAND)
        } else if (wall - exchange).abs() > 0.0 {
            model * HEAT_RATIO_BAND
        } else {
            model
        }
    };
    r * hp / te
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl WallModel {
    /// The columns of the wall faces of `d`; `walls` lists the wall faces
    /// (face indices) of the model.
    pub fn new(section: &WallModelSection, d: &Discretisation, walls: &[usize]) -> Result<Self> {
        let depth = section.exchange_layer + usize::from(section.tssc);
        let mut columns = Vec::with_capacity(walls.len());
        for &f in walls {
            let s = d.face_area.get(f);
            let area = dot(s, s).sqrt();
            if area <= 0.0 {
                continue;
            }
            let normal = [-s[0] / area, -s[1] / area, -s[2] / area];
            let xf = d.face_centroid.get(f);
            let mut cells = vec![d.owner[f] as usize];
            let mut came = f;
            while cells.len() < depth {
                let c = *cells.last().unwrap_or(&0);
                let (a, b) = (d.cell_ptr[c] as usize, d.cell_ptr[c + 1] as usize);
                let mut best: Option<(f64, usize)> = None;
                for &e in &d.cell_faces[a..b] {
                    let g = foehncraft_kernels::unpack_face(e).0;
                    if g == came || g >= d.n_interior {
                        continue;
                    }
                    let sg = d.face_area.get(g);
                    let ag = dot(sg, sg).sqrt();
                    // outward from c
                    let sign = if d.owner[g] as usize == c { 1.0 } else { -1.0 };
                    let cos = sign * dot(sg, normal) / ag;
                    if cos > 0.7 && best.is_none_or(|(b, _)| cos > b) {
                        best = Some((cos, g));
                    }
                }
                let Some((_, g)) = best else { break };
                let next = if d.owner[g] as usize == c {
                    d.neighbour[g] as usize
                } else {
                    d.owner[g] as usize
                };
                if next >= d.n_cells {
                    break;
                }
                cells.push(next);
                came = g;
            }
            let dist = cells
                .iter()
                .map(|&c| {
                    let x = d.cell_centroid.get(c);
                    dot([x[0] - xf[0], x[1] - xf[1], x[2] - xf[2]], normal)
                })
                .collect();
            columns.push(Column {
                face: f,
                normal,
                cells,
                dist,
                area,
            });
        }
        if columns.is_empty() {
            return Err(bad("les.wall_model", "no wall faces for the wall model"));
        }
        let n = columns.len();
        Ok(Self {
            section: section.clone(),
            state: vec![ColumnState::default(); n],
            u_tau: vec![0.0; n],
            nu_w: vec![0.0; n],
            device_fit: Self::fits_device(section, &columns),
            columns,
            step: None,
            device: None,
        })
    }

    /// The columns can run in the kernels `wall_model_columns` and
    /// `wall_model_cells` (GPU plan G6): always without TSSC; with TSSC
    /// when no cell is in two columns, since the correction of one column
    /// would otherwise be read and overwritten by the next one in the order
    /// of the host loop (columns at an edge between two walls), which a
    /// loop on the device does not keep.
    pub fn runs_on_device(&self) -> bool {
        self.device_fit
    }

    fn fits_device(section: &WallModelSection, columns: &[Column]) -> bool {
        let deep = columns
            .iter()
            .any(|c| c.cells.len() > foehncraft_kernels::les::WALL_MAX_DEPTH);
        if deep {
            return false;
        }
        if !section.tssc {
            return true;
        }
        let mut cells: Vec<usize> = columns
            .iter()
            .flat_map(|c| c.cells.iter().copied())
            .collect();
        let n = cells.len();
        cells.sort_unstable();
        cells.dedup();
        cells.len() == n
    }

    /// [`Self::update`] on the device (GPU plan G6): the wall-face
    /// viscosities into `wall` (per boundary face) and, with `tssc`, the
    /// corrected ν_sgs into `nu_sgs`, from the device's velocity `u` and
    /// boundary velocity `ub`, without a copy of a field. `rho` gives the
    /// density of a cell, `mu` is the laminar viscosity; the density and
    /// the kinematic viscosity of the column cells go up when they change.
    /// `friction` brings u_τ of the columns to the host (one number per
    /// wall face, for the thermal wall model).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn update_on_device(
        &mut self,
        dev: &mut dyn crate::device::FlowDevice,
        n_interior: usize,
        u: crate::device::Buf3,
        ub: crate::device::Buf3,
        nu_sgs: crate::device::Buf,
        wall: crate::device::Buf,
        rho: &dyn Fn(usize) -> f64,
        mu: f64,
        step: usize,
        dt: f64,
        friction: bool,
    ) -> Result<()> {
        if self.device.is_none() {
            let mut ptr = vec![0u32];
            let (mut cells, mut dist) = (Vec::new(), Vec::new());
            let mut normal: [Vec<f64>; 3] = Default::default();
            let mut face = Vec::with_capacity(self.columns.len());
            for c in &self.columns {
                face.push((c.face - n_interior) as u32);
                cells.extend(c.cells.iter().map(|&x| x as u32));
                dist.extend(&c.dist);
                ptr.push(cells.len() as u32);
                for (n, x) in normal.iter_mut().zip(c.normal) {
                    n.push(x);
                }
            }
            dev.wall_model_setup(&crate::device::WallColumns {
                face: &face,
                ptr: &ptr,
                cells: &cells,
                dist: &dist,
                normal: &normal,
                tssc: self.section.tssc,
            })?;
            self.device = Some(OnDevice {
                ptr,
                cells,
                ..Default::default()
            });
        }
        let new_step = self.step != Some(step);
        self.step = Some(step);
        let Some(d) = self.device.as_mut() else {
            return Ok(());
        };
        let rho_slot: Vec<f64> = d.cells.iter().map(|&c| rho(c as usize)).collect();
        let nu_slot: Vec<f64> = rho_slot.iter().map(|r| mu / r).collect();
        if rho_slot != d.rho || nu_slot != d.nu {
            dev.wall_model_properties(&rho_slot, &nu_slot)?;
            d.rho = rho_slot;
            d.nu = nu_slot;
        }
        for (w, p) in self.nu_w.iter_mut().zip(&d.ptr) {
            *w = d.nu[*p as usize];
        }
        let filter = (self.section.time_filter > 0.0)
            .then(|| ((dt / self.section.time_filter).min(1.0), !d.started));
        let tssc = self.section.tssc.then(|| {
            let t_avg = self.section.tssc_average.unwrap_or(100.0 * dt);
            let e = if d.time == 0.0 {
                1.0
            } else {
                (dt / t_avg).min(1.0)
            };
            if new_step {
                d.time += dt;
            }
            (e, d.time >= t_avg)
        });
        d.started = true;
        dev.wall_model(&crate::device::WallModelOps {
            u,
            ub,
            nu_sgs,
            wall,
            layer: self.section.exchange_layer,
            new_step,
            filter,
            tssc,
        })?;
        if friction {
            self.u_tau = dev.wall_model_friction()?;
        }
        Ok(())
    }

    /// The number of wall faces and the shortest column (layers).
    pub fn summary(&self) -> (usize, usize) {
        (
            self.columns.len(),
            self.columns
                .iter()
                .map(|c| c.cells.len())
                .min()
                .unwrap_or(0),
        )
    }

    /// Renumbers the columns for ranks (LES6): their cells become
    /// positions in the returned list of cells (sorted), their wall faces
    /// the column number, so that [`Self::update`] with `n_interior = 0`
    /// reads the boundary velocity of column k at k. Returns the cells and
    /// the boundary face (face − `n_interior`) of every column.
    pub fn compact(&mut self, n_interior: usize) -> (Vec<usize>, Vec<usize>) {
        let mut cells: Vec<usize> = self
            .columns
            .iter()
            .flat_map(|c| c.cells.iter().copied())
            .collect();
        cells.sort_unstable();
        cells.dedup();
        let faces = self
            .columns
            .iter()
            .map(|c| c.face.saturating_sub(n_interior))
            .collect();
        for (k, col) in self.columns.iter_mut().enumerate() {
            for c in &mut col.cells {
                // (every column cell is in the list)
                *c = cells.binary_search(c).unwrap_or_else(|i| i);
            }
            col.face = k;
        }
        (cells, faces)
    }

    /// The wall-face viscosities (face, μ_w) and the corrected cell
    /// viscosities: `n_interior` the number of interior faces (a face f
    /// takes the boundary values at f − `n_interior`), `u` the cell
    /// velocity, `ub` the boundary velocity (per boundary face), `nu` the
    /// cell ν (kinematic, laminar), `rho` the cell density, `nu_sgs` the
    /// subgrid viscosity per cell (corrected in place with `tssc`); `step`
    /// and `dt` of the time step.
    #[allow(clippy::too_many_arguments)]
    pub fn update(
        &mut self,
        n_interior: usize,
        u: &[Vec<f64>; 3],
        ub: &[Vec<f64>; 3],
        nu: &[f64],
        rho: &[f64],
        nu_sgs: &mut [f64],
        step: usize,
        dt: f64,
    ) -> Vec<(usize, f64)> {
        let new_step = self.step != Some(step);
        self.step = Some(step);
        let ni = n_interior;
        let filter = self.section.time_filter;
        let t_avg = self.section.tssc_average.unwrap_or(100.0 * dt);
        let mut out = Vec::with_capacity(self.columns.len());
        for (k, col) in self.columns.iter().enumerate() {
            let fb = col.face - ni;
            let uw = [ub[0][fb], ub[1][fb], ub[2][fb]];
            let rel = |c: usize| {
                let v = [u[0][c] - uw[0], u[1][c] - uw[1], u[2][c] - uw[2]];
                let vn = dot(v, col.normal);
                [
                    v[0] - vn * col.normal[0],
                    v[1] - vn * col.normal[1],
                    v[2] - vn * col.normal[2],
                ]
            };
            let layer = self.section.exchange_layer.min(col.cells.len());
            let ce = col.cells[layer - 1];
            let h = col.dist[layer - 1];
            let mut ue = rel(ce);
            let st = &mut self.state[k];
            if filter > 0.0 {
                // once per step, with the velocity at the start of the step
                let f = st.filtered.get_or_insert(ue);
                if new_step {
                    let e = (dt / filter).min(1.0);
                    for i in 0..3 {
                        f[i] = (1.0 - e) * f[i] + e * ue[i];
                    }
                }
                ue = *f;
            }
            let c1 = col.cells[0];
            let nu_w = nu[c1];
            let ut = wm::friction_velocity(dot(ue, ue).sqrt(), h, nu_w, wm::KAPPA, wm::A_PLUS);
            self.u_tau[k] = ut;
            self.nu_w[k] = nu_w;
            let u1 = rel(c1);
            let s1 = dot(u1, u1).sqrt();
            let dn = col.dist[0];
            let mu_w = if s1 > 1e-12 {
                rho[c1] * ut * ut * dn / s1
            } else {
                rho[c1] * nu_w
            };
            out.push((col.face, mu_w));
            if !self.section.tssc {
                continue;
            }
            // the running averages, once per step
            let m = col.cells.len();
            if new_step {
                let e = if st.time == 0.0 {
                    1.0
                } else {
                    (dt / t_avg).min(1.0)
                };
                if st.mean.len() != m {
                    st.mean = vec![[0.0; 3]; m];
                    st.product = vec![[0.0; 6]; m];
                    st.nu_sgs = vec![0.0; m];
                }
                st.tau = (1.0 - e) * st.tau + e * ut * ut;
                st.u_tau = (1.0 - e) * st.u_tau + e * ut;
                for (j, &c) in col.cells.iter().enumerate() {
                    let v = [u[0][c] - uw[0], u[1][c] - uw[1], u[2][c] - uw[2]];
                    let pr = [
                        v[0] * v[0],
                        v[1] * v[1],
                        v[2] * v[2],
                        v[0] * v[1],
                        v[0] * v[2],
                        v[1] * v[2],
                    ];
                    for (m, x) in st.mean[j].iter_mut().zip(v) {
                        *m = (1.0 - e) * *m + e * x;
                    }
                    for (m, x) in st.product[j].iter_mut().zip(pr) {
                        *m = (1.0 - e) * *m + e * x;
                    }
                    st.nu_sgs[j] = (1.0 - e) * st.nu_sgs[j] + e * nu_sgs[c];
                }
                st.time += dt;
            }
            // the correction needs the cell above the exchange layer and a
            // settled average
            if m < self.section.exchange_layer + 1 || st.time < t_avg {
                continue;
            }
            let n = col.normal;
            let me = st.mean[layer - 1];
            let men = dot(me, n);
            let mut et = [me[0] - men * n[0], me[1] - men * n[1], me[2] - men * n[2]];
            let l = dot(et, et).sqrt();
            if l <= 1e-12 {
                continue;
            }
            for e in &mut et {
                *e /= l;
            }
            let big_u: Vec<f64> = st.mean.iter().map(|v| dot(*v, et)).collect();
            let cov = |j: usize| {
                // ⟨u_t' u_n'⟩ = e_tᵀ (⟨u uᵀ⟩ − ⟨u⟩⟨u⟩ᵀ) n
                let p = st.product[j];
                let r = [[p[0], p[3], p[4]], [p[3], p[1], p[5]], [p[4], p[5], p[2]]];
                let mu = st.mean[j];
                let mut s = 0.0;
                for a in 0..3 {
                    for b in 0..3 {
                        s += et[a] * (r[a][b] - mu[a] * mu[b]) * n[b];
                    }
                }
                s
            };
            // dU/dy at cell j: the parabola through j−1, j, j+1 (the wall
            // U = 0 at y = 0 below the wall cell)
            let point = |j: isize| -> (f64, f64) {
                if j < 0 {
                    (0.0, 0.0)
                } else {
                    (col.dist[j as usize], big_u[j as usize])
                }
            };
            let slope = |j: usize| {
                let (y0, u0) = point(j as isize - 1);
                let (y1, u1) = point(j as isize);
                let (y2, u2) = point(j as isize + 1);
                let (a, b) = (y1 - y0, y2 - y1);
                (u2 - u1) * a / (b * (a + b)) + (u1 - u0) * b / (a * (a + b))
            };
            let top = layer; // the cell above the exchange layer
            let tau_top = (nu[col.cells[top]] + st.nu_sgs[top]) * slope_top(&col.dist, &big_u, top)
                - cov(top);
            let y_top = col.dist[top];
            for j in 0..layer {
                let y = col.dist[j];
                let tau = st.tau + (tau_top - st.tau) * y / y_top;
                let g = slope(j);
                if g <= 1e-12 {
                    continue;
                }
                let c = col.cells[j];
                let v = (tau + cov(j)) / g - nu[c];
                nu_sgs[c] = v.clamp(0.0, wm::KAPPA * st.u_tau * y);
            }
        }
        out
    }

    /// The wall faces with the u_τ of the last update, for the thermal
    /// wall model of the scalar equations.
    pub fn heat_faces(&self) -> Vec<HeatFace> {
        let layer = self.section.exchange_layer;
        self.columns
            .iter()
            .enumerate()
            .map(|(k, c)| {
                let l = layer.min(c.cells.len());
                HeatFace {
                    face: c.face,
                    wall_cell: c.cells[0],
                    exchange_cell: c.cells[l - 1],
                    y_wall: c.dist[0],
                    h: c.dist[l - 1],
                    u_tau: self.u_tau[k],
                    nu: self.nu_w[k],
                }
            })
            .collect()
    }

    /// The columns' wall faces.
    pub fn faces(&self) -> impl Iterator<Item = usize> + '_ {
        self.columns.iter().map(|c| c.face)
    }

    /// The mean u_τ over the wall faces (area-weighted).
    pub fn mean_u_tau(&self) -> f64 {
        let (mut s, mut a) = (0.0, 0.0);
        for (c, u) in self.columns.iter().zip(&self.u_tau) {
            s += c.area * u;
            a += c.area;
        }
        if a > 0.0 { s / a } else { 0.0 }
    }
}

/// dU/dy at the top cell of a column: one-sided from the two cells below.
fn slope_top(dist: &[f64], u: &[f64], top: usize) -> f64 {
    if top == 0 {
        return if dist[0] > 0.0 { u[0] / dist[0] } else { 0.0 };
    }
    let (y0, u0) = if top >= 2 {
        (dist[top - 2], u[top - 2])
    } else {
        (0.0, 0.0)
    };
    let (y1, u1, y2, u2) = (dist[top - 1], u[top - 1], dist[top], u[top]);
    // the parabola through the three points, its slope at y2
    let (a, b) = (y1 - y0, y2 - y1);
    let d10 = (u1 - u0) / a;
    let d21 = (u2 - u1) / b;
    d21 + (d21 - d10) * b / (a + b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn face() -> HeatFace {
        HeatFace {
            face: 0,
            wall_cell: 0,
            exchange_cell: 2,
            y_wall: 0.01,
            h: 0.05,
            u_tau: 0.05,
            nu: 1e-5,
        }
    }

    #[test]
    fn the_heat_ratio_gives_the_flux_of_the_exchange_point() {
        use foehncraft_kernels::turb::thermal;
        let hf = face();
        let law = |y: f64| thermal::kader(y, 0.71);
        let (hp, yp) = (250.0, 50.0);
        let te = law(hp);
        // a profile on the wall law: the ratio is that of the law and the
        // flux k_w (T_w − T_P)/d_n is h_e (T_w − T_e)
        let (tw, q) = (400.0, 2.0);
        let t1 = tw - q * law(yp);
        let t3 = tw - q * te;
        let f = heat_ratio(&hf, law, tw, t1, t3, false);
        let r = f * te / hp;
        assert!((r - te / law(yp)).abs() < 1e-12, "{r}");
        assert!((f * (tw - t1) - hp * (tw - t3) / te).abs() < 1e-9 * hp);
        // off the law: the flux of the exchange point while the ratio is in
        // the band
        let t1b = tw - 0.7 * q * law(yp);
        let g = heat_ratio(&hf, law, tw, t1b, t3, false);
        assert!((g * (tw - t1b) - hp * (tw - t3) / te).abs() < 1e-9 * hp);
        // a wall cell at the wall temperature, or on the other side of it:
        // the band's ends, never a negative conductivity
        let m = te / law(yp);
        let hi = heat_ratio(&hf, law, tw, tw, t3, false) * te / hp;
        assert!((hi - m * HEAT_RATIO_BAND).abs() < 1e-12, "{hi}");
        let lo = heat_ratio(&hf, law, tw, tw + 1.0, t3, false) * te / hp;
        assert!((lo - m / HEAT_RATIO_BAND).abs() < 1e-12, "{lo}");
        // no temperature difference at all: the equilibrium ratio
        let eq = heat_ratio(&hf, law, tw, tw, tw, false) * te / hp;
        assert!((eq - m).abs() < 1e-12);
        // a heat-flux wall takes the equilibrium ratio
        let fl = heat_ratio(&hf, law, tw, t1b, t3, true) * te / hp;
        assert!((fl - m).abs() < 1e-12);
        // no u_τ yet: not defined (the caller keeps the molecular value)
        let mut z = hf;
        z.u_tau = 0.0;
        assert!(heat_ratio(&z, law, tw, t1, t3, false).is_nan());
    }

    #[test]
    fn the_top_slope_is_exact_for_a_parabola() {
        let dist = [0.1, 0.3, 0.6];
        let u: Vec<f64> = dist.iter().map(|y| 2.0 * y - y * y).collect();
        let s = slope_top(&dist, &u, 2);
        assert!((s - (2.0 - 2.0 * 0.6)).abs() < 1e-12, "{s}");
    }
}
