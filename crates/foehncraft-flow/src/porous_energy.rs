//! The two temperatures of porous regions (D271, porous plan stage PM2):
//! the gas and the matrix of a porous cell each have their own temperature
//! (local thermal non-equilibrium; Schumann 1929; Kaviany 1995, ch. 3;
//! Nield & Bejan 2017, sec. 2.2.2),
//!
//!   gas:    ε ρ_g c_g ∂T_g/∂t + ∇·(Ċ T_g) − T_g ∇·Ċ = ∇·(ε k_g ∇T_g) + h a (T_s − T_g)
//!   matrix: (1 − ε) ρ_s ∂h_s/∂t = ∇·(K_s ∇T_s) + h a (T_g − T_s).
//!
//! The gas temperature is the temperature of the energy equation, one field
//! with the clear gas around the region; its region has a material of its
//! own with ε ρ_g and ε k_g ([`crate::scalar`]). The matrix temperature adds
//! one row per porous cell to the same matrix, coupled to the gas row of
//! its cell by h a V and to the matrix rows of its porous neighbours by the
//! conduction of the effective tensor K_s (D272), so gas and matrix are
//! solved in one linear system every outer iteration (monolithic, as the
//! solids of D158): the exchange is exact within the iteration however
//! large h a is. The device assembles the energy rows as for any case;
//! this module takes the matrix as CSR, adds the matrix rows and solves
//! the extended system with BiCGStab and Jacobi on the host (one process,
//! serial in this stage; ranks in PM5). On a GPU backend the same code
//! reads the energy rows from the device and writes the gas temperature
//! back (GPU plan G9): per outer iteration the matrix values, the
//! right-hand side, the diagonal and the temperature down, the temperature
//! up. The storage of the
//! matrix is conservative in its enthalpy h_s(T) (D150): linearised at the
//! current T_s, exact at convergence.
//!
//! The matrix is adiabatic at the faces of the region (to the clear gas, to
//! a solid region, at the boundaries): it takes and gives heat through the
//! gas only. Its contact with a housing (D274) is a later step.

use crate::device::{Buf, FlowDevice};
use crate::energy::{Enthalpy, Material};
use crate::materials::Curve;
use crate::porous::{SolidK, Transfer};
use anyhow::Result;
use foehncraft_fv::disc::Discretisation;

/// The water activity, the drying rate per volume and (sucrose film) the
/// stickiness on the cells of a moist matrix.
pub type MoistureOutputs = (Vec<f64>, Vec<f64>, Option<Vec<f64>>);

/// One porous region with two temperatures in the report of a solve.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct PorousHeat {
    /// The region.
    pub region: String,
    /// Volume mean of the gas temperature over the region (K).
    pub gas_mean: f64,
    /// Volume mean of the matrix temperature (K).
    pub matrix_mean: f64,
    /// Lowest and highest matrix temperature (K).
    pub matrix_min: f64,
    /// See `matrix_min`.
    pub matrix_max: f64,
    /// The sensible heat held by the matrix, ∫ (1 − ε) ρ_s h_s(T_s) dV
    /// (J, h_s = 0 at 298.15 K).
    pub matrix_heat: f64,
    /// The heat from the gas into the matrix, Σ h a V (T_g − T_s) (W).
    pub exchange: f64,
    /// Mass-weighted mean moisture of the matrix (kg/kg dry solid), with
    /// `[regions.<name>.porous.moisture]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moisture_mean: Option<f64>,
    /// Lowest and highest moisture (kg/kg).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moisture_min: Option<f64>,
    /// See `moisture_min`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moisture_max: Option<f64>,
    /// The liquid held by the matrix (kg).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub liquid: Option<f64>,
    /// The vapour the gas receives from the matrix (kg/s; negative:
    /// condensation onto the matrix).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vapour: Option<f64>,
    /// The latent (and condensing vapour) heat into the matrix (W).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub latent: Option<f64>,
    /// The heat from the matrix into the solid regions it touches (W,
    /// D274), with such contact.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contact: Option<f64>,
    /// Volume mean of the Nusselt number of the channels, where it follows
    /// the flow (D273).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nusselt_mean: Option<f64>,
    /// Volume mean of the channel Reynolds number, as `nusselt_mean`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reynolds_mean: Option<f64>,
    /// The storage figures, with `storage = { hot, cold }` (D275).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub storage: Option<Storage>,
}

/// The matrix of one porous region.
#[derive(Debug, Clone)]
struct Region {
    name: String,
    /// The material of the matrix (ρ_s, c_s(T), k_s(T)).
    solid: Material,
    /// h_s(T) of the matrix.
    h: Enthalpy,
    /// ε.
    eps: f64,
    /// a (1/m).
    area: f64,
    transfer: Transfer,
    /// k_g(T) of the gas (the Nusselt form of h).
    k_gas: Curve,
    /// μ_g(T) and c_p,g(T) of the gas (the Reynolds and Prandtl numbers of
    /// the developing flow, D273).
    mu_gas: Curve,
    cp_gas: Curve,
    /// e₁, e₂, e₃ of the region.
    axes: [[f64; 3]; 3],
    k: SolidK,
    /// The storage temperatures (D275).
    storage: Option<crate::porous::StorageSection>,
}

impl Region {
    /// h (W/(m² K)) at the gas temperature `tg`, with the Nusselt number
    /// `nu` of the cell where it depends on the flow.
    fn h_at(&self, tg: f64, nu: f64) -> f64 {
        match &self.transfer {
            Transfer::Fixed(h) => *h,
            Transfer::Nusselt { nu, dh } => nu * self.k_gas.at(tg) / dh,
            Transfer::Developing { dh, .. } | Transfer::Table { dh, .. } => {
                nu * self.k_gas.at(tg) / dh
            }
        }
    }

    /// The Nusselt number of a cell with the superficial mass flux `g`
    /// along the channels (kg/(m² s)) at the gas temperature `tg`, and
    /// whether a table held it inside its range.
    fn nusselt(&self, g: f64, tg: f64) -> (f64, f64, bool) {
        match &self.transfer {
            Transfer::Developing {
                dh,
                length,
                eps,
                simultaneous,
            } => {
                let mu = self.mu_gas.at(tg);
                let re = g.abs() * dh / (eps * mu);
                let pr = mu * self.cp_gas.at(tg) / self.k_gas.at(tg);
                let xs = length / (dh * re * pr);
                (
                    crate::porous::developing_nusselt(xs, pr, *simultaneous),
                    re,
                    true,
                )
            }
            Transfer::Table { dh, eps, table } => {
                let re = g.abs() * dh / (eps * self.mu_gas.at(tg));
                let (nu, inside) = table.at(re, tg);
                (nu, re, inside)
            }
            Transfer::Fixed(_) => (f64::NAN, f64::NAN, true),
            Transfer::Nusselt { nu, .. } => (*nu, f64::NAN, true),
        }
    }

    /// The effective conductivity of the matrix along the unit normal `n`
    /// at `t` (W/(m K)).
    fn k_normal(&self, t: f64, n: [f64; 3]) -> f64 {
        let k = match self.k {
            SolidK::Values(v) => v,
            SolidK::Factors(f) => {
                let ks = self.solid.k.at(t);
                f.map(|x| x * ks)
            }
        };
        (0..3)
            .map(|i| {
                let c = (0..3).map(|d| self.axes[i][d] * n[d]).sum::<f64>();
                k[i] * c * c
            })
            .sum()
    }
}

/// A face between two matrix rows.
#[derive(Debug, Clone, Copy)]
struct Face {
    rows: [u32; 2],
    /// |S|²/(d·S).
    dgeo: f64,
    /// Unit normal.
    n: [f64; 3],
    /// Owner weight of the face interpolation.
    w: f64,
}

/// The storage figures of a porous region (D275).
#[derive(Debug, Clone, Copy, Default, PartialEq, serde::Serialize)]
pub struct Storage {
    /// The heat held by the matrix above `cold` (J).
    pub stored_heat: f64,
    /// `stored_heat` over the heat of a matrix all at `hot`.
    pub utilisation: f64,
    /// The depth of the thermocline (the matrix half way between cold and
    /// hot) from the hot end along the first axis (m).
    pub front: f64,
    /// Its thickness, from 90 % to 10 % of the way (m), clipped to the
    /// region: from the hot end while that is below 90 %, to the cold end
    /// while that is above 10 %; zero for a matrix above 90 % everywhere.
    pub thickness: f64,
    /// The length of the region along its first axis (m).
    pub length: f64,
}

/// The depth of θ = 0.5 from the hot end and the distance between θ = 0.9
/// and θ = 0.1 (clipped to the region), of the slab profile `slabs` = (s, θ) rising in s, over a
/// region from `start` with `length` along s. The hot end is the end
/// with the larger θ; a profile above (below) one half everywhere has its
/// front at the cold (hot) end.
pub fn thermocline(slabs: &[(f64, f64)], start: f64, length: f64) -> (f64, f64) {
    if slabs.is_empty() {
        return (0.0, 0.0);
    }
    let hot_first = slabs[0].1 >= slabs[slabs.len() - 1].1;
    // depth from the hot end, θ along the depth
    let prof: Vec<(f64, f64)> = if hot_first {
        slabs.iter().map(|&(s, t)| (s - start, t)).collect()
    } else {
        slabs
            .iter()
            .rev()
            .map(|&(s, t)| (start + length - s, t))
            .collect()
    };
    // the first fall through `level` from the hot end
    let cross = |level: f64| -> Option<f64> {
        if prof[0].1 < level {
            return Some(0.0);
        }
        for w in prof.windows(2) {
            let ((d0, t0), (d1, t1)) = (w[0], w[1]);
            if t0 >= level && t1 < level {
                return Some(d0 + (d1 - d0) * (t0 - level) / (t0 - t1));
            }
        }
        None
    };
    let front = cross(0.5).unwrap_or(length);
    // clipped to the region: from the hot end while it is below 90 %, to
    // the cold end while that is above 10 %
    let thickness = match cross(0.9) {
        Some(a) => cross(0.1).unwrap_or(length) - a,
        None => 0.0,
    };
    (front, thickness)
}

/// The name of the matrix temperature in the outputs and the restart file.
pub const FIELD: &str = "matrix_temperature";

/// The matrix temperatures of the porous regions of an energy mesh.
#[derive(Debug, Clone)]
pub struct Matrix {
    regions: Vec<Region>,
    /// The energy cell of each matrix row.
    cell: Vec<u32>,
    /// The region of each row.
    region: Vec<u32>,
    /// The volume of each row's cell.
    vol: Vec<f64>,
    faces: Vec<Face>,
    /// The CSR pattern of the energy matrix in its sliced-ELL storage:
    /// per cell `ptr[c]..ptr[c+1]` into (`pos`, `col`).
    ptr: Vec<usize>,
    pos: Vec<u32>,
    col: Vec<u32>,
    /// T_s per row (K).
    pub ts: Vec<f64>,
    /// The old levels n, n−1 and the one before (transient).
    old: Option<[Vec<f64>; 3]>,
    /// The last valid values (D63).
    valid: Option<Vec<f64>>,
    /// h a V (T_g − T_s) per row of the last solve (W): the heat into the
    /// matrix.
    pub exchange: Vec<f64>,
    /// The moisture of the rows of moist regions ([`crate::moisture`]).
    pub moisture: Option<Moisture>,
    /// The cell centroid of each row (the thermocline along the axis).
    centroid: Vec<[f64; 3]>,
    /// The Nusselt number of each row where h follows the flow (D273),
    /// and its channel Reynolds number.
    pub nu: Vec<f64>,
    /// See `nu`.
    pub re: Vec<f64>,
    /// The faces of each row for its mass flux along the channels:
    /// (row, face, |n·e₁|); G = Σ |n·e₁| |ṁ_f| / Σ (n·e₁)² |S_f| is the
    /// superficial mass flux along e₁ (exact for a flow along e₁).
    flow_faces: Vec<(u32, u32, f64)>,
    /// Σ (n·e₁)² |S| over the faces of each row.
    flow_area: Vec<f64>,
    /// Points that a Nusselt table held at the end of its range, out of
    /// all rows of the last update (POR004), and the range of Re met.
    pub table_outside: (usize, usize, f64, f64),
    /// The faces between a matrix row and a cell of a solid region that
    /// it conducts into (D274).
    contact: Vec<Contact>,
    /// The materials of the solids of `contact`.
    contact_mats: Vec<Material>,
    /// The heat from each matrix row into the solids it touches (W).
    pub contact_heat: Vec<f64>,
}

/// A face between a matrix row and a solid cell (D274).
#[derive(Debug, Clone, Copy)]
struct Contact {
    row: u32,
    cell: u32,
    mat: u32,
    /// |S|²/(d·S).
    dgeo: f64,
    /// Unit normal.
    n: [f64; 3],
    /// The share of the distance on the porous side.
    share: f64,
}

/// The moisture of the matrix rows ([`crate::moisture`]).
#[derive(Debug, Clone)]
pub struct Moisture {
    /// The model of each region (`None`: a dry region).
    models: Vec<Option<crate::moisture::Model>>,
    /// The scalar field of the vapour (`Y_H2O`).
    pub vapour_field: String,
    /// The operating pressure (Pa).
    p_op: f64,
    /// X per row (kg/kg dry solid).
    pub x: Vec<f64>,
    /// X at the levels n and n − 1.
    old: [Vec<f64>; 2],
    valid: Option<Vec<f64>>,
    /// The latent heat into each row, linearised: q = q₀ − q₁ T_s (W, W/K).
    lin: Vec<[f64; 2]>,
    /// The latent heat into each row of the last solve (W).
    pub latent: Vec<f64>,
    /// G (kg/s) and Y_s of each row, frozen for an outer iteration.
    frozen: Vec<[f64; 2]>,
    /// The vapour the gas received from each row (kg/s).
    pub rate: Vec<f64>,
}

/// The sources of the moist matrices for the gas: the species rows of
/// [`crate::scalar::SpraySpecies`], the heat rows (cell, Q + G T*, G) of
/// the energy equation and the mass of the continuity (kg/s).
pub struct MoistureRows {
    /// (cell, a, b, s_c, ρ V).
    pub species: Vec<(u32, f64, f64, f64, f64)>,
    /// (cell, Q + G T*, G).
    pub heat: Vec<(u32, f64, f64)>,
    /// (cell, kg/s).
    pub mass: Vec<(u32, f64)>,
}

/// One porous region with its cells, for [`Matrix::new`].
pub struct RegionSpec {
    /// The region.
    pub name: String,
    /// The material of its matrix.
    pub solid: Material,
    /// Whether c_s follows T.
    pub dependent: bool,
    /// The resolved thermal values.
    pub thermal: crate::porous::Thermal,
    /// k_g(T) of its gas (unscaled).
    pub k_gas: Curve,
    /// μ_g(T) of its gas.
    pub mu_gas: Curve,
    /// c_p,g(T) of its gas.
    pub cp_gas: Curve,
    /// The storage temperatures (D275).
    pub storage: Option<crate::porous::StorageSection>,
    /// Its frame.
    pub axes: [[f64; 3]; 3],
    /// Its cells of the energy mesh.
    pub cells: Vec<u32>,
}

impl Matrix {
    /// The matrix rows of `specs` on the energy discretisation `disc`, with
    /// the start temperatures `t0` of the energy cells.
    pub fn new(
        disc: &Discretisation,
        specs: Vec<RegionSpec>,
        t0: &[f64],
        transient: bool,
    ) -> Result<Self> {
        let nc = disc.n_cells;
        let mut row = vec![u32::MAX; nc];
        let (mut cell, mut region, mut vol) = (Vec::new(), Vec::new(), Vec::new());
        let mut regions = Vec::with_capacity(specs.len());
        for (ri, s) in specs.into_iter().enumerate() {
            for &c in &s.cells {
                anyhow::ensure!(
                    row[c as usize] == u32::MAX,
                    "porous region `{}`: cell {c} is in two porous regions",
                    s.name
                );
                row[c as usize] = cell.len() as u32;
                cell.push(c);
                region.push(ri as u32);
                vol.push(disc.cell_volume[c as usize]);
            }
            let h = if s.dependent {
                Enthalpy::of(&s.solid.cp)
            } else {
                Enthalpy::constant(s.solid.cp.at(s.solid.t_ref))
            };
            regions.push(Region {
                name: s.name,
                h,
                eps: s.thermal.porosity,
                area: s.thermal.area,
                transfer: s.thermal.transfer,
                k_gas: s.k_gas,
                mu_gas: s.mu_gas,
                cp_gas: s.cp_gas,
                axes: s.axes,
                k: s.thermal.solid_k,
                solid: s.solid,
                storage: s.storage,
            });
        }
        let mut faces = Vec::new();
        for f in 0..disc.n_interior {
            let (o, n) = (disc.owner[f] as usize, disc.neighbour[f] as usize);
            if row[o] == u32::MAX || row[n] == u32::MAX {
                continue;
            }
            let s = [
                disc.face_area.x[f],
                disc.face_area.y[f],
                disc.face_area.z[f],
            ];
            let a = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            faces.push(Face {
                rows: [row[o], row[n]],
                dgeo: disc.dgeo[f],
                n: s.map(|x| x / a),
                w: disc.weight[f],
            });
        }
        // the storage positions of the CSR rows (as Discretisation::matrix_csr)
        let sell = &disc.sell;
        let mut ptr = Vec::with_capacity(nc + 1);
        ptr.push(0);
        let (mut pos, mut col) = (Vec::new(), Vec::new());
        for c in 0..nc {
            let lo = disc.cell_ptr[c] as usize;
            let hi = disc.cell_ptr[c + 1] as usize;
            let len = 1 + disc.cell_faces[lo..hi]
                .iter()
                .filter(|&&e| foehncraft_kernels::unpack_face(e).0 < disc.n_interior)
                .count();
            for j in 0..len {
                let k = sell.pos(c, j);
                pos.push(k as u32);
                col.push(sell.col[k]);
            }
            ptr.push(pos.len());
        }
        // the faces of each row for its mass flux along the channels
        let mut flow_faces = Vec::new();
        let mut flow_area = vec![0.0; cell.len()];
        for (r, &c) in cell.iter().enumerate() {
            let e1 = regions[region[r] as usize].axes[0];
            let c = c as usize;
            for k in disc.cell_ptr[c] as usize..disc.cell_ptr[c + 1] as usize {
                let f = foehncraft_kernels::unpack_face(disc.cell_faces[k]).0;
                let sv = [
                    disc.face_area.x[f],
                    disc.face_area.y[f],
                    disc.face_area.z[f],
                ];
                let a = (sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]).sqrt();
                if a <= 0.0 {
                    continue;
                }
                let d = (sv[0] * e1[0] + sv[1] * e1[1] + sv[2] * e1[2]) / a;
                if d.abs() > 1e-6 {
                    flow_faces.push((r as u32, f as u32, d.abs()));
                    flow_area[r] += d * d * a;
                }
            }
        }
        let centroid: Vec<[f64; 3]> = cell
            .iter()
            .map(|&c| {
                let c = c as usize;
                [
                    disc.cell_centroid.x[c],
                    disc.cell_centroid.y[c],
                    disc.cell_centroid.z[c],
                ]
            })
            .collect();
        let ts: Vec<f64> = cell.iter().map(|&c| t0[c as usize]).collect();
        let n = ts.len();
        // the start Nusselt number: no flow yet (the long-brick limit)
        let nu: Vec<f64> = (0..n)
            .map(|r| regions[region[r] as usize].nusselt(0.0, ts[r]).0)
            .collect();
        Ok(Self {
            centroid,
            nu,
            re: vec![0.0; n],
            flow_faces,
            flow_area,
            table_outside: (0, 0, f64::NAN, f64::NAN),
            contact: Vec::new(),
            contact_mats: Vec::new(),
            contact_heat: vec![0.0; n],
            regions,
            cell,
            region,
            vol,
            faces,
            ptr,
            pos,
            col,
            old: transient.then(|| [ts.clone(), ts.clone(), ts.clone()]),
            valid: None,
            exchange: vec![0.0; n],
            ts,
            moisture: None,
        })
    }

    /// Gives the rows of the regions with a model in `models` (one entry
    /// per region, in the order of the specs) a moisture: `x0` per energy
    /// cell (kg/kg), the vapour field `vapour_field`, the operating
    /// pressure `p_op`.
    pub fn set_moisture(
        &mut self,
        models: Vec<Option<crate::moisture::Model>>,
        vapour_field: String,
        p_op: f64,
        x0: &[f64],
    ) {
        let n = self.len();
        let x: Vec<f64> = (0..n)
            .map(|r| {
                if models[self.region[r] as usize].is_some() {
                    x0[self.cell[r] as usize].max(0.0)
                } else {
                    0.0
                }
            })
            .collect();
        self.moisture = Some(Moisture {
            models,
            vapour_field,
            p_op,
            old: [x.clone(), x.clone()],
            x,
            valid: None,
            lin: vec![[0.0; 2]; n],
            latent: vec![0.0; n],
            frozen: vec![[0.0; 2]; n],
            rate: vec![0.0; n],
        });
    }

    /// The dry solid mass of row `r` (kg).
    fn dry_mass(&self, r: usize) -> f64 {
        let g = &self.regions[self.region[r] as usize];
        (1.0 - g.eps) * g.solid.rho * self.vol[r]
    }

    /// The rates of the moist rows at the iterate (module
    /// [`crate::moisture`]): gas temperature `t`, gas c_p `cp` and density
    /// `rho` per energy cell, the thermodynamic
    /// pressure `p0` (`None`: the operating pressure) and the time step
    /// `dt` (transient). Freezes G and Y_s for the outer iteration, sets
    /// the linearised latent heat of the matrix rows and returns the
    /// sources of the gas.
    pub fn moisture_rows(
        &mut self,
        t: &[f64],
        cp: &[f64],
        rho: &[f64],
        p0: Option<f64>,
        dt: Option<f64>,
    ) -> Option<MoistureRows> {
        let n = self.len();
        let mut out = MoistureRows {
            species: Vec::new(),
            heat: Vec::new(),
            mass: Vec::new(),
        };
        let mut lin = vec![[0.0; 2]; n];
        let mut frozen = vec![[0.0; 2]; n];
        {
            let m = self.moisture.as_ref()?;
            let p = p0.unwrap_or(m.p_op);
            for r in 0..n {
                let ri = self.region[r] as usize;
                let Some(md) = m.models[ri].as_ref() else {
                    continue;
                };
                let g = &self.regions[ri];
                let c = self.cell[r] as usize;
                let (tg, ts, x) = (t[c], self.ts[r], m.x[r]);
                let v = self.vol[r];
                let mut gm = match md.beta {
                    Some(b) => b * g.area * v * rho[c],
                    None => g.h_at(tg, self.nu[r]) * g.area * v / (cp[c] * md.le23),
                };
                let mut ys = md.surface_fraction(x, ts, p);
                let dys = (md.surface_fraction(x, ts + 0.01, p)
                    - md.surface_fraction(x, ts - 0.01, p))
                    / 0.02;
                if let Some(dt) = dt {
                    // the moisture of the new level in the rate (backward
                    // Euler, eliminated locally): Y_s(Xⁿ⁺¹) ≈ Y_s(X*) + k
                    // (Xⁿ⁺¹ − X*) with Xⁿ⁺¹ = Xⁿ − Δt S_v/M gives S_v =
                    // G' (Y_s' − Y), G' = G/(1 + G k Δt/M), Y_s' = Y_s(X*)
                    // + k (Xⁿ − X*); the explicit Y_s(X*) would overshoot
                    // by G k Δt/M (10³ in a bed of sugar below its critical
                    // moisture) and the outer iterations would diverge;
                    // with it the moisture cannot fall below zero where
                    // Y_s falls with X (the sorption range), and the clamp
                    // of the update catches the last free liquid
                    let mass = self.dry_mass(r);
                    let xo = m.old[0][r];
                    let dx = 1e-3 * x.max(1e-6);
                    let k = ((md.surface_fraction(x + dx, ts, p) - ys) / dx).max(0.0);
                    gm /= 1.0 + gm * k * dt / mass;
                    ys = (ys + k * (xo - x)).max(0.0);
                }
                frozen[r] = [gm, ys];
                // the gas receives the rate the last vapour solve realised
                // (the mass, its dilution and its heat): at the stale Y of
                // the iterate, G (Y_s − Y) is up to 10⁴ times the vapour the
                // gas can take in a step when G is large (a fine bed), and
                // such a source would blow up the flow; converged, the two
                // agree
                let sv = m.rate[r];
                out.species.push((c as u32, gm * ys, gm, sv, rho[c] * v));
                out.mass.push((c as u32, sv));
                if sv > 0.0 {
                    out.heat.push((c as u32, sv * md.cpv * ts, sv * md.cpv));
                } else {
                    out.heat.push((c as u32, 0.0, 0.0));
                }
                // the latent heat L (S_v + G_T dY_s/dT (T_s − T_s*)), implicit
                // in T_s with the slope the gas can follow: G_T, G in series
                // with the storage of the gas of the cell, ρ V/Δt (with the
                // frozen Y the full G would pin T_s to that Y)
                let gt = match dt {
                    Some(dt) => 1.0 / (1.0 / gm + dt / (rho[c] * v)),
                    None => gm,
                };
                let l = md.latent_heat(ts);
                let mut q0 = -l * (sv - gt * dys * ts);
                if sv < 0.0 {
                    q0 -= sv * md.cpv * (tg - ts);
                }
                lin[r] = [q0, l * gt * dys.max(0.0)];
                if dys < 0.0 {
                    lin[r][0] -= l * gt * dys * ts;
                }
            }
        }
        let m = self.moisture.as_mut()?;
        m.lin = lin;
        m.frozen = frozen;
        Some(out)
    }

    /// After the vapour solve: the vapour the gas received from each moist
    /// row with the new mass fraction `y`, and with a time step `dt` the
    /// moisture of the new level (backward Euler, X ≥ 0).
    pub fn moisture_update(&mut self, y: &[f64], dt: Option<f64>) {
        let n = self.len();
        let mass: Vec<f64> = (0..n).map(|r| self.dry_mass(r)).collect();
        let Some(m) = self.moisture.as_mut() else {
            return;
        };
        for r in 0..n {
            if m.models[self.region[r] as usize].is_none() {
                continue;
            }
            let [gm, ys] = m.frozen[r];
            let sv = gm * (ys - y[self.cell[r] as usize]);
            m.rate[r] = sv;
            if let Some(dt) = dt {
                m.x[r] = (m.old[0][r] - dt * sv / mass[r]).max(0.0);
            }
        }
    }

    /// The latent heat into the matrices of the last solve (W), with a
    /// moisture.
    pub fn latent_total(&self) -> Option<f64> {
        use foehncraft_core::exact::ExactSumIter as _;
        self.moisture.as_ref().map(|m| m.latent.iter().exact_sum())
    }

    /// The moisture on the energy cells: X in the moist rows, 0 elsewhere,
    /// and the level before (restart), with a moisture.
    pub fn moisture_field(&self, nc: usize) -> Option<(Vec<f64>, Vec<f64>)> {
        let m = self.moisture.as_ref()?;
        let (mut v, mut o) = (vec![0.0; nc], vec![0.0; nc]);
        for (r, &c) in self.cell.iter().enumerate() {
            v[c as usize] = m.x[r];
            o[c as usize] = m.old[0][r];
        }
        Some((v, o))
    }

    /// The water activity a_w(X, T_s) of the moist rows and the rate of
    /// drying per volume (kg/(m³ s), the vapour into the gas; negative:
    /// condensation) on the energy cells, 0 elsewhere.
    pub fn moisture_outputs(&self, nc: usize) -> Option<MoistureOutputs> {
        let m = self.moisture.as_ref()?;
        let (mut a, mut q) = (vec![0.0; nc], vec![0.0; nc]);
        // the stickiness of a sucrose film (A4); −1000 K elsewhere
        let mut sticky = vec![-1000.0; nc];
        let mut any_sticky = false;
        for (r, &c) in self.cell.iter().enumerate() {
            if let Some(md) = &m.models[self.region[r] as usize] {
                a[c as usize] = md.isotherm.activity(m.x[r], self.ts[r]);
                q[c as usize] = m.rate[r] / self.vol[r];
                if let Some(s) = md.isotherm.stickiness(m.x[r], self.ts[r]) {
                    sticky[c as usize] = s;
                    any_sticky = true;
                }
            }
        }
        Some((a, q, any_sticky.then_some(sticky)))
    }

    /// Sets the moisture (and its level before) from fields on the energy
    /// cells (restart).
    pub fn load_moisture(&mut self, field: &[f64], old: Option<&[f64]>) {
        let cell = self.cell.clone();
        let Some(m) = self.moisture.as_mut() else {
            return;
        };
        for (r, &c) in cell.iter().enumerate() {
            if let Some(&x) = field.get(c as usize) {
                m.x[r] = x;
                m.old[0][r] = x;
            }
            if let Some(o) = old
                && let Some(&x) = o.get(c as usize)
            {
                m.old[0][r] = x;
            }
        }
    }

    /// True when the heat transfer coefficient of a region follows the
    /// flow (developing flow per brick or a Nusselt table, D273).
    pub fn needs_flow(&self) -> bool {
        self.regions.iter().any(|g| g.transfer.needs_flow())
    }

    /// The Nusselt numbers of the rows from the face mass fluxes
    /// `mass_flux` (kg/s, the faces of the energy mesh) and the gas
    /// temperature `tg` of the energy cells (D273).
    pub fn set_flow(&mut self, mass_flux: &[f64], tg: &[f64]) {
        if !self.needs_flow() {
            return;
        }
        let mut g = vec![0.0; self.len()];
        for &(r, f, d) in &self.flow_faces {
            if let Some(m) = mass_flux.get(f as usize) {
                g[r as usize] += d * m.abs();
            }
        }
        let (mut out, mut all) = (0, 0);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for r in 0..self.len() {
            let reg = &self.regions[self.region[r] as usize];
            if !reg.transfer.needs_flow() {
                continue;
            }
            let gr = if self.flow_area[r] > 0.0 {
                g[r] / self.flow_area[r]
            } else {
                0.0
            };
            let (nu, re, inside) = reg.nusselt(gr, tg[self.cell[r] as usize]);
            self.nu[r] = nu;
            self.re[r] = re;
            if matches!(reg.transfer, Transfer::Table { .. }) {
                all += 1;
                lo = lo.min(re);
                hi = hi.max(re);
                if !inside {
                    out += 1;
                }
            }
        }
        if all > 0 {
            self.table_outside = (out, all, lo, hi);
        }
    }

    /// The faces between the matrix rows and the cells of solid regions
    /// (D274): `solid` gives per energy cell the index into `mats` of its
    /// solid material (`None` for the gas and the porous cells).
    pub fn set_contact(
        &mut self,
        disc: &Discretisation,
        solid: &[Option<u32>],
        mats: Vec<Material>,
    ) {
        let nc = disc.n_cells;
        let mut row = vec![u32::MAX; nc];
        for (r, &c) in self.cell.iter().enumerate() {
            row[c as usize] = r as u32;
        }
        self.contact.clear();
        for f in 0..disc.n_interior {
            let (o, n) = (disc.owner[f] as usize, disc.neighbour[f] as usize);
            let (r, c, share) = match (row[o], row[n]) {
                (r, u32::MAX) if r != u32::MAX => (r, n, 1.0 - disc.weight[f]),
                (u32::MAX, r) if r != u32::MAX => (r, o, disc.weight[f]),
                _ => continue,
            };
            let Some(mat) = solid.get(c).copied().flatten() else {
                continue;
            };
            let sv = [
                disc.face_area.x[f],
                disc.face_area.y[f],
                disc.face_area.z[f],
            ];
            let a = (sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]).sqrt();
            self.contact.push(Contact {
                row: r,
                cell: c as u32,
                mat,
                dgeo: disc.dgeo[f],
                n: sv.map(|x| x / a),
                share,
            });
        }
        self.contact_mats = mats;
    }

    /// The number of faces in contact with solid regions (D274).
    pub fn contact_faces(&self) -> usize {
        self.contact.len()
    }

    /// The heat from the matrix of each region into the solids it touches
    /// over the last solve (W).
    pub fn contact_by_region(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.regions.len()];
        for (r, q) in self.contact_heat.iter().enumerate() {
            out[self.region[r] as usize] += q;
        }
        out
    }

    /// The storage figures of each region with `storage` (D275): stored
    /// heat relative to `cold` (J), the utilisation, and the depth of the
    /// thermocline from the hot end with its thickness (m), from the
    /// matrix temperature averaged over slabs across the first axis.
    pub fn storage_report(&self) -> Vec<Option<Storage>> {
        let mut out = Vec::with_capacity(self.regions.len());
        for (i, g) in self.regions.iter().enumerate() {
            let Some(st) = g.storage else {
                out.push(None);
                continue;
            };
            let rows: Vec<usize> = (0..self.len())
                .filter(|&r| self.region[r] as usize == i)
                .collect();
            let (mut q, mut qmax) = (0.0, 0.0);
            let e1 = g.axes[0];
            let s_of = |r: usize| {
                let c = self.centroid[r];
                c[0] * e1[0] + c[1] * e1[1] + c[2] * e1[2]
            };
            let (mut smin, mut smax) = (f64::INFINITY, f64::NEG_INFINITY);
            let mut hsum = 0.0;
            for &r in &rows {
                let m = (1.0 - g.eps) * g.solid.rho * self.vol[r];
                q += m * (g.h.at(self.ts[r]) - g.h.at(st.cold));
                qmax += m * (g.h.at(st.hot) - g.h.at(st.cold));
                let s = s_of(r);
                smin = smin.min(s);
                smax = smax.max(s);
                // the cell's length along the axis: V over its cross
                // section, Σ (n·e₁)² |S| / 2 (two end faces of a hexahedron)
                hsum += if self.flow_area[r] > 0.0 {
                    2.0 * self.vol[r] / self.flow_area[r]
                } else {
                    self.vol[r].cbrt()
                };
            }
            if rows.is_empty() {
                out.push(None);
                continue;
            }
            // slabs of one cell length along the axis, centred on the cells
            let h = (hsum / rows.len() as f64).max(f64::MIN_POSITIVE);
            let range = smax - smin;
            let nb = ((range / h).round() as usize + 1).clamp(1, 100_000);
            let width = if nb > 1 { range / (nb - 1) as f64 } else { h };
            let (mut tv, mut vv) = (vec![0.0; nb], vec![0.0; nb]);
            for &r in &rows {
                let b = (((s_of(r) - smin) / width).round() as usize).min(nb - 1);
                tv[b] += self.vol[r] * self.ts[r];
                vv[b] += self.vol[r];
            }
            let slabs: Vec<(f64, f64)> = (0..nb)
                .filter(|&b| vv[b] > 0.0)
                .map(|b| {
                    let s = smin + b as f64 * width;
                    let theta = (tv[b] / vv[b] - st.cold) / (st.hot - st.cold);
                    (s, theta)
                })
                .collect();
            let length = range + h;
            let (front, thickness) = thermocline(&slabs, smin - 0.5 * h, length);
            out.push(Some(Storage {
                stored_heat: q,
                utilisation: if qmax != 0.0 { q / qmax } else { 0.0 },
                front,
                thickness,
                length,
            }));
        }
        out
    }
    /// The number of matrix rows.
    pub fn len(&self) -> usize {
        self.ts.len()
    }

    /// True without matrix rows.
    pub fn is_empty(&self) -> bool {
        self.ts.is_empty()
    }

    /// The region names.
    pub fn names(&self) -> Vec<String> {
        self.regions.iter().map(|r| r.name.clone()).collect()
    }

    /// The matrix temperature on the energy cells: T_s in the porous
    /// cells, `t` (the temperature of the energy equation) elsewhere.
    pub fn field(&self, t: &[f64]) -> Vec<f64> {
        let mut v = t.to_vec();
        for (r, &c) in self.cell.iter().enumerate() {
            v[c as usize] = self.ts[r];
        }
        v
    }

    /// The report per region, with the gas temperature `tg` of the energy
    /// cells.
    pub fn report(&self, tg: &[f64]) -> Vec<PorousHeat> {
        let mut out: Vec<PorousHeat> = self
            .regions
            .iter()
            .map(|r| PorousHeat {
                region: r.name.clone(),
                matrix_min: f64::INFINITY,
                matrix_max: f64::NEG_INFINITY,
                ..PorousHeat::default()
            })
            .collect();
        let mut vol = vec![0.0; self.regions.len()];
        let mut dry = vec![0.0; self.regions.len()];
        for r in 0..self.len() {
            let i = self.region[r] as usize;
            let g = &self.regions[i];
            let v = self.vol[r];
            let o = &mut out[i];
            vol[i] += v;
            o.gas_mean += v * tg[self.cell[r] as usize];
            o.matrix_mean += v * self.ts[r];
            o.matrix_min = o.matrix_min.min(self.ts[r]);
            o.matrix_max = o.matrix_max.max(self.ts[r]);
            o.matrix_heat += (1.0 - g.eps) * g.solid.rho * v * g.h.at(self.ts[r]);
            o.exchange += self.exchange[r];
            if let Some(m) = &self.moisture
                && m.models[i].is_some()
            {
                let w = (1.0 - g.eps) * g.solid.rho * v;
                let x = m.x[r];
                *o.liquid.get_or_insert(0.0) += w * x;
                *o.vapour.get_or_insert(0.0) += m.rate[r];
                *o.latent.get_or_insert(0.0) += m.latent[r];
                o.moisture_min = Some(o.moisture_min.map_or(x, |a| a.min(x)));
                o.moisture_max = Some(o.moisture_max.map_or(x, |a| a.max(x)));
                dry[i] += w;
            }
        }
        let mut nv = vec![0.0; self.regions.len()];
        for r in 0..self.len() {
            let i = self.region[r] as usize;
            if self.regions[i].transfer.needs_flow() {
                let o = &mut out[i];
                *o.nusselt_mean.get_or_insert(0.0) += self.vol[r] * self.nu[r];
                *o.reynolds_mean.get_or_insert(0.0) += self.vol[r] * self.re[r];
                nv[i] += self.vol[r];
            }
        }
        if !self.contact.is_empty() {
            for (o, q) in out.iter_mut().zip(self.contact_by_region()) {
                o.contact = Some(q);
            }
        }
        for (o, st) in out.iter_mut().zip(self.storage_report()) {
            o.storage = st;
        }
        for (((o, v), d), w) in out.iter_mut().zip(vol).zip(dry).zip(nv) {
            if w > 0.0 {
                o.nusselt_mean = o.nusselt_mean.map(|x| x / w);
                o.reynolds_mean = o.reynolds_mean.map(|x| x / w);
            }
            if v > 0.0 {
                o.gas_mean /= v;
                o.matrix_mean /= v;
            }
            if d > 0.0 {
                o.moisture_mean = o.liquid.map(|l| l / d);
            }
        }
        out
    }

    /// Per region: the heat held by the matrix relative to `t_ref`,
    /// ∫ (1 − ε) ρ_s (h_s(T_s) − h_s(t_ref)) dV (J), and the heat into it
    /// over the last solve, Σ h a V (T_g − T_s) (W).
    pub fn heat(&self, t_ref: f64) -> Vec<(String, f64, f64)> {
        let mut out: Vec<(String, f64, f64)> = self
            .regions
            .iter()
            .map(|r| (r.name.clone(), 0.0, 0.0))
            .collect();
        for r in 0..self.len() {
            let g = &self.regions[self.region[r] as usize];
            let m = (1.0 - g.eps) * g.solid.rho * self.vol[r];
            let o = &mut out[self.region[r] as usize];
            o.1 += m * (g.h.at(self.ts[r]) - g.h.at(t_ref));
            o.2 += self.exchange[r];
        }
        out
    }

    /// Per region: the heat stored by the matrix in the last time step
    /// (W), in the form of the time scheme: Σ (1 − ε) ρ_s V (a₀ h_s(T_s) +
    /// a₁ h_s(T_s,n) + a₂ h_s(T_s,n−1)) / Δt.
    pub fn storage(&self, a: [f64; 3], dt: f64) -> Vec<f64> {
        let mut out = vec![0.0; self.regions.len()];
        let Some(old) = &self.old else {
            return out;
        };
        for r in 0..self.len() {
            let g = &self.regions[self.region[r] as usize];
            let mut l = a[0] * g.h.at(self.ts[r]) + a[1] * g.h.at(old[0][r]);
            if a[2] != 0.0 {
                l += a[2] * g.h.at(old[1][r]);
            }
            out[self.region[r] as usize] += (1.0 - g.eps) * g.solid.rho * self.vol[r] * l / dt;
            // the sensible heat of the held liquid, as the matrix rows
            if let Some(m) = &self.moisture
                && let Some(md) = &m.models[self.region[r] as usize]
            {
                let mut w = a[0] * self.ts[r] + a[1] * old[0][r];
                if a[2] != 0.0 {
                    w += a[2] * old[1][r];
                }
                out[self.region[r] as usize] +=
                    (1.0 - g.eps) * g.solid.rho * self.vol[r] * m.x[r] * md.cl * w / dt;
            }
        }
        out
    }

    /// The label of a region's matrix in the heat reports.
    pub fn label(region: &str) -> String {
        format!("{region} matrix")
    }

    /// Start of a time step: T_s,n−1 ← T_s,n, T_s,n ← T_s (`has_old`), and
    /// the start value extrapolated with `extrapolate`, as the energy field.
    pub fn step_start(&mut self, has_old: bool, extrapolate: Option<f64>) {
        if let Some(m) = &mut self.moisture {
            if has_old {
                m.old[1] = m.old[0].clone();
            }
            m.old[0] = m.x.clone();
        }
        let Some(old) = &mut self.old else {
            return;
        };
        old[2] = old[1].clone();
        if has_old {
            old[1] = old[0].clone();
        }
        old[0] = self.ts.clone();
        if has_old && let Some(w) = extrapolate {
            for ((t, a), b) in self.ts.iter_mut().zip(&old[0]).zip(&old[1]) {
                *t = (1.0 + w) * a - w * b;
            }
        }
    }

    /// Takes the last step back exactly.
    pub fn step_back(&mut self) {
        if let Some(m) = &mut self.moisture {
            m.x = m.old[0].clone();
            m.old[0] = m.old[1].clone();
        }
        if let Some(old) = &mut self.old {
            self.ts = old[0].clone();
            old[0] = old[1].clone();
            old[1] = old[2].clone();
        }
    }

    /// Keeps the values as the last valid state (D63).
    pub fn keep_valid(&mut self) {
        self.valid = Some(self.ts.clone());
        if let Some(m) = &mut self.moisture {
            m.valid = Some(m.x.clone());
        }
    }

    /// Puts the last valid values back.
    pub fn rewind(&mut self) {
        if let Some(v) = &self.valid {
            self.ts = v.clone();
        }
        if let Some(m) = &mut self.moisture
            && let Some(v) = &m.valid
        {
            m.x = v.clone();
        }
    }

    /// After a rewind of a time step: the level n−1 back into level n.
    pub fn rewind_levels(&mut self) {
        if let Some(old) = &mut self.old {
            old[0] = old[1].clone();
        }
        if let Some(m) = &mut self.moisture {
            m.old[0] = m.old[1].clone();
        }
    }

    /// The level before the current one on the energy cells (restart: the
    /// level n−1 of the next step), as [`Matrix::field`].
    pub fn old_field(&self, t: &[f64]) -> Option<Vec<f64>> {
        let old = self.old.as_ref()?;
        let mut v = t.to_vec();
        for (r, &c) in self.cell.iter().enumerate() {
            v[c as usize] = old[0][r];
        }
        Some(v)
    }

    /// Sets T_s (and the level before) from fields on the energy cells
    /// (restart).
    pub fn load(&mut self, field: &[f64], old: Option<&[f64]>) -> Result<()> {
        let nc = self.ptr.len() - 1;
        anyhow::ensure!(
            field.len() == nc,
            "the matrix temperature of {} cells, {nc} expected",
            field.len()
        );
        for (r, &c) in self.cell.iter().enumerate() {
            self.ts[r] = field[c as usize];
        }
        if let (Some(lv), Some(o)) = (&mut self.old, old)
            && o.len() == nc
        {
            for (r, &c) in self.cell.iter().enumerate() {
                lv[0][r] = o[c as usize];
            }
        }
        Ok(())
    }

    /// Solves the energy rows `val`, `rhs` (the device assembly, relaxed
    /// with `alpha`; `diag` the relaxed diagonal) together with the matrix
    /// rows; `phi` holds the gas temperature (start value in, solution
    /// out). `time` = (1/Δt, a₀, a₁, a₂) of a time step. Returns the
    /// iterations, ‖b − A x₀‖ and the residual scale of the extended
    /// system (as [`foehncraft_kernels::scalar::residual_parts`]).
    #[allow(clippy::too_many_arguments)]
    pub fn solve(
        &mut self,
        dev: &mut dyn FlowDevice,
        val: Buf,
        rhs: Buf,
        diag: Buf,
        phi: Buf,
        alpha: f64,
        time: Option<(f64, [f64; 3])>,
        tol: f64,
        max_iter: usize,
    ) -> Result<(usize, f64, f64)> {
        let v = dev.download(val)?;
        let mut b = dev.download(rhs)?;
        let dg = dev.download(diag)?;
        let tg = dev.download(phi)?;
        let nc = self.ptr.len() - 1;
        let ns = self.len();
        let n = nc + ns;
        // h a V per row
        let hv: Vec<f64> = (0..ns)
            .map(|r| {
                let g = &self.regions[self.region[r] as usize];
                g.h_at(tg[self.cell[r] as usize], self.nu[r]) * g.area * self.vol[r]
            })
            .collect();
        // the rows of the extended matrix: (column, value), the diagonal first
        let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(n);
        let mut a_unrel = vec![0.0; n];
        for c in 0..nc {
            let mut r: Vec<(u32, f64)> = (self.ptr[c]..self.ptr[c + 1])
                .map(|k| (self.col[k], v[self.pos[k] as usize]))
                .collect();
            a_unrel[c] = dg[c] * alpha;
            rows.push(std::mem::take(&mut r));
        }
        for (s, &h) in hv.iter().enumerate() {
            let c = self.cell[s] as usize;
            if let Some(d) = rows[c].iter_mut().find(|e| e.0 as usize == c) {
                d.1 += h;
            }
            rows[c].push(((nc + s) as u32, -h));
            a_unrel[c] += h;
        }
        // the matrix rows: exchange, conduction, storage
        let mut srow: Vec<Vec<(u32, f64)>> = (0..ns)
            .map(|s| vec![((nc + s) as u32, hv[s]), (self.cell[s], -hv[s])])
            .collect();
        let mut sb = vec![0.0; ns];
        for f in &self.faces {
            let [p, q] = f.rows.map(|x| x as usize);
            let t = 0.5 * (self.ts[p] + self.ts[q]);
            let (gp, gq) = (
                &self.regions[self.region[p] as usize],
                &self.regions[self.region[q] as usize],
            );
            let kp = gp.k_normal(t, f.n);
            let kq = gq.k_normal(t, f.n);
            // series of the two half cells (the owner weight w is the share
            // of the neighbour's distance)
            let k = if self.region[p] == self.region[q] {
                kp
            } else if kp > 0.0 && kq > 0.0 {
                1.0 / ((1.0 - f.w) / kp + f.w / kq)
            } else {
                0.0
            };
            let g = k * f.dgeo;
            srow[p][0].1 += g;
            srow[q][0].1 += g;
            srow[p].push(((nc + q) as u32, -g));
            srow[q].push(((nc + p) as u32, -g));
        }
        // the contact of the matrix with the solids it touches (D274): the
        // effective conductivity of the matrix in series with the solid's
        let mut gc = Vec::with_capacity(self.contact.len());
        for ct in &self.contact {
            let (p, c) = (ct.row as usize, ct.cell as usize);
            let g = &self.regions[self.region[p] as usize];
            let kp = g.k_normal(self.ts[p], ct.n);
            let m = &self.contact_mats[ct.mat as usize];
            let kh = m.k_along(tg[c], ct.n);
            let k = if kp > 0.0 && kh > 0.0 {
                1.0 / (ct.share / kp + (1.0 - ct.share) / kh)
            } else {
                0.0
            };
            let gg = k * ct.dgeo;
            gc.push(gg);
            srow[p][0].1 += gg;
            srow[p].push((c as u32, -gg));
            if let Some(d) = rows[c].iter_mut().find(|e| e.0 as usize == c) {
                d.1 += gg;
            }
            rows[c].push(((nc + p) as u32, -gg));
            a_unrel[c] += gg;
        }
        if let (Some((inv_dt, a)), Some(old)) = (time, &self.old) {
            for s in 0..ns {
                let g = &self.regions[self.region[s] as usize];
                let m = (1.0 - g.eps) * g.solid.rho * self.vol[s] * inv_dt;
                let t = self.ts[s];
                let cp = if g.h.is_constant() {
                    g.solid.cp.at(g.solid.t_ref)
                } else {
                    g.solid.cp.at(t)
                };
                srow[s][0].1 += m * a[0] * cp;
                sb[s] -= m
                    * (a[0] * (g.h.at(t) - cp * t)
                        + a[1] * g.h.at(old[0][s])
                        + a[2] * g.h.at(old[1][s]));
                // the sensible heat of the held liquid (c_l X per kg)
                if let Some(mo) = &self.moisture
                    && let Some(md) = &mo.models[self.region[s] as usize]
                {
                    let w = m * mo.x[s] * md.cl;
                    srow[s][0].1 += w * a[0];
                    sb[s] -= w * (a[1] * old[0][s] + a[2] * old[1][s]);
                }
            }
        }
        // the latent heat of the moist rows, q = q₀ − q₁ T_s
        if let Some(mo) = &self.moisture {
            for s in 0..ns {
                if mo.models[self.region[s] as usize].is_some() {
                    srow[s][0].1 += mo.lin[s][1];
                    sb[s] += mo.lin[s][0];
                }
            }
        }
        for s in 0..ns {
            let a = srow[s][0].1;
            a_unrel[nc + s] = a;
            srow[s][0].1 = a / alpha;
            sb[s] += (1.0 / alpha - 1.0) * a * self.ts[s];
        }
        rows.extend(srow);
        b.extend(sb);
        let a = foehncraft_fv::amg::Csr::from_rows(n, rows);
        let mut x: Vec<f64> = tg[..nc].iter().chain(&self.ts).copied().collect();
        // the residual scale ‖a x‖ + ‖b − (a/α − a) x‖
        let ad = diagonal(&a);
        let (mut sv, mut sw) = (0.0, 0.0);
        for i in 0..n {
            let p = a_unrel[i] * x[i];
            let q = b[i] - (ad[i] - a_unrel[i]) * x[i];
            sv += p * p;
            sw += q * q;
        }
        let scale = (sv.sqrt() + sw.sqrt()).max(f64::MIN_POSITIVE);
        let (its, r0) = bicgstab(&a, &ad, &b, &mut x, tol, max_iter);
        for (s, t) in self.ts.iter_mut().enumerate() {
            *t = x[nc + s];
        }
        for s in 0..ns {
            self.exchange[s] = hv[s] * (x[self.cell[s] as usize] - self.ts[s]);
        }
        self.contact_heat.iter_mut().for_each(|q| *q = 0.0);
        for (ct, gg) in self.contact.iter().zip(&gc) {
            self.contact_heat[ct.row as usize] +=
                gg * (self.ts[ct.row as usize] - x[ct.cell as usize]);
        }
        if let Some(mo) = &mut self.moisture {
            for s in 0..ns {
                if mo.models[self.region[s] as usize].is_some() {
                    mo.latent[s] = mo.lin[s][0] - mo.lin[s][1] * self.ts[s];
                }
            }
        }
        dev.upload(phi, &x[..nc])?;
        Ok((its, r0, scale))
    }
}

fn diagonal(a: &foehncraft_fv::amg::Csr) -> Vec<f64> {
    (0..a.n_rows)
        .map(|i| {
            a.row(i)
                .find(|e| e.0 == i)
                .map_or(1.0, |e| if e.1 != 0.0 { e.1 } else { 1.0 })
        })
        .collect()
}

fn spmv(a: &foehncraft_fv::amg::Csr, x: &[f64], y: &mut [f64]) {
    for (i, yi) in y.iter_mut().enumerate() {
        *yi = a.row(i).map(|(j, v)| v * x[j]).sum();
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// BiCGStab with Jacobi on the host (deterministic: sequential sums), to
/// ‖r‖ ≤ `tol` ‖r₀‖. Returns the iterations and ‖r₀‖.
pub(crate) fn bicgstab(
    a: &foehncraft_fv::amg::Csr,
    d: &[f64],
    b: &[f64],
    x: &mut [f64],
    tol: f64,
    max_iter: usize,
) -> (usize, f64) {
    let n = b.len();
    let mut r = vec![0.0; n];
    spmv(a, x, &mut r);
    for i in 0..n {
        r[i] = b[i] - r[i];
    }
    let r0 = dot(&r, &r).sqrt();
    let target = tol * r0;
    if r0 == 0.0 {
        return (0, 0.0);
    }
    let rh = r.clone();
    let mut p = r.clone();
    let (mut ph, mut vv, mut s, mut sh, mut t) = (
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
    );
    let mut rho = dot(&rh, &r);
    for it in 1..=max_iter {
        if rho == 0.0 {
            return (it - 1, r0);
        }
        for i in 0..n {
            ph[i] = p[i] / d[i];
        }
        spmv(a, &ph, &mut vv);
        let rv = dot(&rh, &vv);
        if rv == 0.0 {
            return (it - 1, r0);
        }
        let alpha = rho / rv;
        for i in 0..n {
            s[i] = r[i] - alpha * vv[i];
        }
        if dot(&s, &s).sqrt() <= target {
            for i in 0..n {
                x[i] += alpha * ph[i];
            }
            return (it, r0);
        }
        for i in 0..n {
            sh[i] = s[i] / d[i];
        }
        spmv(a, &sh, &mut t);
        let tt = dot(&t, &t);
        let omega = if tt > 0.0 { dot(&t, &s) / tt } else { 0.0 };
        for i in 0..n {
            x[i] += alpha * ph[i] + omega * sh[i];
            r[i] = s[i] - omega * t[i];
        }
        if dot(&r, &r).sqrt() <= target || omega == 0.0 {
            return (it, r0);
        }
        let rho_new = dot(&rh, &r);
        let beta = (rho_new / rho) * (alpha / omega);
        rho = rho_new;
        for i in 0..n {
            p[i] = r[i] + beta * (p[i] - omega * vv[i]);
        }
    }
    (max_iter, r0)
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_thermocline_of_a_linear_profile() {
        // θ falls linearly from 1 at s = 0 to 0 at s = 1 (ten slabs)
        let slabs: Vec<(f64, f64)> = (0..10)
            .map(|i| {
                let s = 0.05 + 0.1 * i as f64;
                (s, 1.0 - s)
            })
            .collect();
        let (f, t) = super::thermocline(&slabs, 0.0, 1.0);
        assert!(
            (f - 0.5).abs() < 1e-12 && (t - 0.8).abs() < 1e-12,
            "{f} {t}"
        );
        // the hot end at the top of s: the same from the other side
        let rev: Vec<(f64, f64)> = slabs.iter().map(|&(s, th)| (1.0 - s, th)).rev().collect();
        let (f2, t2) = super::thermocline(&rev, 0.0, 1.0);
        assert!((f2 - f).abs() < 1e-12 && (t2 - t).abs() < 1e-12);
        // a hot end below 90 % and a cold end above 10 %: clipped
        let warm: Vec<(f64, f64)> = slabs.iter().map(|&(s, th)| (s, 0.15 + 0.7 * th)).collect();
        let (_, t3) = super::thermocline(&warm, 0.0, 1.0);
        assert!((t3 - 1.0).abs() < 1e-12, "{t3}");
        // all charged: no front left
        let hot: Vec<(f64, f64)> = slabs.iter().map(|&(s, _)| (s, 0.95)).collect();
        assert_eq!(super::thermocline(&hot, 0.0, 1.0), (1.0, 0.0));
    }

    use super::*;

    #[test]
    fn bicgstab_solves_a_small_nonsymmetric_system() {
        let a = foehncraft_fv::amg::Csr::from_rows(
            3,
            vec![
                vec![(0, 4.0), (1, -1.0)],
                vec![(0, -2.0), (1, 5.0), (2, -1.0)],
                vec![(1, -1.5), (2, 3.0)],
            ],
        );
        let xe = [1.0, 2.0, 3.0];
        let mut b = vec![0.0; 3];
        spmv(&a, &xe, &mut b);
        let mut x = vec![0.0; 3];
        let d = diagonal(&a);
        bicgstab(&a, &d, &b, &mut x, 1e-14, 50);
        for i in 0..3 {
            assert!((x[i] - xe[i]).abs() < 1e-10, "{x:?}");
        }
    }
}
