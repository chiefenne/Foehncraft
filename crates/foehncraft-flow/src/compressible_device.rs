//! The all-speed terms of the pressure correction on the device (GPU plan
//! G1b): the arrays they need on the device and when they are copied.
//!
//! On one rank and on a mesh at rest the compressibility terms of the
//! pressure-correction rows, the density part of the flux correction, the
//! supersonic outflow faces, the mass part of the shock flux and the
//! momentum after the density refresh of a time step run as kernel entries
//! (`foehncraft_kernels::allspeed`) on the arrays of the device, with the
//! arithmetic of the host loops they replace: the same numbers bit for bit
//! on the CPU, and the GPU the same as the CPU. Before, each pressure
//! matrix crossed to the host and back, and so did the corrected fluxes,
//! the velocity and the face values of the shock flux.
//!
//! The host keeps what it computes (ψ/ρ per cell at the density refresh,
//! k of the shock flux per outer iteration, the supersonic outflow faces
//! per boundary update); a device copy of each is made when a device
//! operation first needs it after it changed. On several ranks the host
//! loops stay (their halo).
//!
//! A deforming mesh (GPU plan G3) takes the same path: the rows and the
//! upwind cell of the flux correction take the flux relative to the moving
//! faces, ṁ − ρ_f Ḟ_f, which the device forms from the grid mass flux it
//! holds (1·ṁ + (−1)·ρ_f Ḟ_f as [`Flow::grid_relative`] forms it, the bits
//! of the host's ṁ − ρ_f Ḟ_f), as the host loops take it (stage AS4).

use super::State;
use crate::device::{AllSpeedEnergyBufs, AllSpeedOp, AllSpeedStorage, Buf, Buf3};
use crate::simplec::Flow;
use anyhow::{Context as _, Result};

/// The device arrays of the all-speed terms on one rank.
#[derive(Debug, Clone, Copy)]
pub(super) struct DeviceBufs {
    /// ψ/ρ per cell.
    inv_p: Buf,
    /// The predicted fluxes of the last rows per face.
    flux: Buf,
    /// The dominance ratio per cell of the last rows.
    ratio: Buf,
    /// k of the shock flux per interior face.
    shock_k: Buf,
    /// The shock flux per interior face.
    shock_flux: Buf,
    /// 1 per boundary face with a supersonic outflow.
    open: Buf,
    /// The cell density before the density refresh of a correction.
    before: Buf,
    /// On a deforming mesh: the flux of the last rows relative to the
    /// moving faces, whose direction picks the upwind cell of the flux
    /// correction (G3).
    carried: Buf,
    /// On a deforming mesh: the grid mass flux and the relative flux of
    /// the Mach test of a density refresh (G3).
    test_grid: Buf,
    test_relative: Buf,
    /// The speed of sound per cell of the Mach test (G1c).
    sound: Buf,
    /// The flags of the Mach test per interior face (G1c).
    mach: Buf,
    /// The temperature per boundary face (G1c).
    tb: Buf,
    /// k ρ̄ of the shock flux per interior face, the mass part of its
    /// coefficients (G1c).
    shock_kr: Buf,
}

/// Which device copies hold the values of the host.
#[derive(Debug, Clone, Default)]
pub(super) struct DeviceSync {
    /// The arrays, allocated at their first use.
    pub(super) bufs: Option<DeviceBufs>,
    /// `inv_p` holds the host's ψ/ρ.
    pub(super) inv_p: bool,
    /// The last rows ran on the device, so `flux` holds their fluxes.
    pub(super) rows: bool,
    /// `shock_k` holds the host's k.
    pub(super) shock_k: bool,
    /// `shock_flux` holds the host's shock flux.
    pub(super) shock_flux: bool,
    /// The supersonic outflow faces that `open` holds.
    pub(super) open: Option<Vec<usize>>,
    /// The pressure per cell that the positivity of this density refresh
    /// downloaded (and wrote back where it cut it), for the pressure
    /// factor of the same refresh (G1c).
    pub(super) pressure: Option<Vec<f64>>,
    /// The arrays of the face loop of the energy source (G1d), allocated
    /// at its first use: K, its gradient and limiter, the face parts, the
    /// ledger parts and the source per cell.
    pub(super) energy: Option<EnergyBufs>,
}

/// The device arrays of the face loop of the energy source (G1d).
#[derive(Debug, Clone, Copy)]
pub(super) struct EnergyBufs {
    kc: Buf,
    grad: Buf3,
    phi: Buf,
    out: Buf,
    into: Buf,
    parts: Buf,
    q: Buf,
}

impl State {
    /// The host changed ψ/ρ (a density refresh).
    pub(super) fn inv_p_changed(&mut self) {
        self.device.inv_p = false;
    }
}

impl Flow {
    /// The all-speed terms of the pressure correction run on the device:
    /// one rank (a mesh at rest or deforming, G3).
    pub(crate) fn all_speed_on_device(&self) -> bool {
        self.compressible.is_some() && self.dev.comm().is_none()
    }

    /// The device arrays (allocated at the first call).
    fn all_speed_bufs(&mut self) -> Result<DeviceBufs> {
        if let Some(b) = self.compressible.as_deref().and_then(|st| st.device.bufs) {
            return Ok(b);
        }
        let d = &self.disc;
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let nb = nf - ni;
        let b = DeviceBufs {
            inv_p: self.dev.alloc(nc)?,
            flux: self.dev.alloc(nf)?,
            ratio: self.dev.alloc(nc)?,
            shock_k: self.dev.alloc(ni.max(1))?,
            shock_flux: self.dev.alloc(ni.max(1))?,
            open: self.dev.alloc(nb.max(1))?,
            before: self.dev.alloc(nc)?,
            carried: self.dev.alloc(nf)?,
            test_grid: self.dev.alloc(nf)?,
            test_relative: self.dev.alloc(nf)?,
            sound: self.dev.alloc(nc)?,
            mach: self.dev.alloc(ni.max(1))?,
            tb: self.dev.alloc(nb.max(1))?,
            shock_kr: self.dev.alloc(ni.max(1))?,
        };
        if let Some(st) = self.compressible.as_deref_mut() {
            st.device.bufs = Some(b);
        }
        Ok(b)
    }

    /// ψ/ρ per cell on the device, copied when the host changed it.
    fn all_speed_inv_p(&mut self) -> Result<Buf> {
        let b = self.all_speed_bufs()?;
        let nc = self.disc.n_cells;
        if let Some(st) = self.compressible.as_deref_mut()
            && !st.device.inv_p
        {
            anyhow::ensure!(
                st.inv_p.len() >= nc,
                "all-speed form: ψ/ρ of {} cells before the first density refresh",
                st.inv_p.len()
            );
            self.dev.upload(b.inv_p, &st.inv_p[..nc])?;
            st.device.inv_p = true;
        }
        Ok(b.inv_p)
    }

    /// k of the shock flux per interior face on the device, when the host
    /// rows would take it (`None` without the shock flux).
    fn all_speed_shock_k(&mut self) -> Result<Option<Buf>> {
        let ni = self.disc.n_interior;
        let b = self.all_speed_bufs()?;
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(None);
        };
        let Some(sh) = st.shock.as_ref().filter(|sh| sh.k.len() == ni && ni > 0) else {
            return Ok(None);
        };
        if !st.device.shock_k {
            self.dev.upload(b.shock_k, &sh.k)?;
            st.device.shock_k = true;
        }
        Ok(Some(b.shock_k))
    }

    /// The shock flux per interior face on the device (`None` when the host
    /// holds no flux of every interior face).
    fn all_speed_shock_flux(&mut self) -> Result<Option<Buf>> {
        let ni = self.disc.n_interior;
        let b = self.all_speed_bufs()?;
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(None);
        };
        let Some(sh) = st.shock.as_ref().filter(|sh| sh.flux.len() == ni && ni > 0) else {
            return Ok(None);
        };
        if !st.device.shock_flux {
            self.dev.upload(b.shock_flux, &sh.flux)?;
            st.device.shock_flux = true;
        }
        Ok(Some(b.shock_flux))
    }

    /// The flags of the supersonic outflow faces on the device (`None`
    /// without such faces).
    fn all_speed_open(&mut self) -> Result<Option<Buf>> {
        let b = self.all_speed_bufs()?;
        let nb = self.disc.n_faces - self.disc.n_interior;
        let Some(st) = self.compressible.as_deref_mut() else {
            return Ok(None);
        };
        if st.open.is_empty() {
            return Ok(None);
        }
        if st.device.open.as_ref() != Some(&st.open) {
            let mut v = vec![0.0; nb.max(1)];
            for &fb in &st.open {
                v[fb] = 1.0;
            }
            self.dev.upload(b.open, &v)?;
            st.device.open = Some(st.open.clone());
        }
        Ok(Some(b.open))
    }

    /// The rows add the outflow faces of a cell in the order of its faces,
    /// the host loop in the order of the list: the same sum while no cell
    /// has two such faces (else the host loop takes the rows).
    fn all_speed_open_rows_ok(&self) -> bool {
        let Some(st) = self.compressible.as_deref() else {
            return false;
        };
        let d = &self.disc;
        let mut owners: Vec<u32> = st
            .open
            .iter()
            .map(|&fb| d.owner[d.n_interior + fb])
            .collect();
        owners.sort_unstable();
        owners.windows(2).all(|w| w[0] != w[1])
    }

    /// [`Flow::compressible_rows_in`] on the device: the compressibility
    /// terms added to `pval` for the predicted fluxes `m`; `false` when the
    /// host loop has to take them.
    pub(super) fn all_speed_rows_device(
        &mut self,
        pval: crate::device::Buf,
        m: Buf,
    ) -> Result<bool> {
        if !self.all_speed_on_device() || !self.all_speed_open_rows_ok() {
            if let Some(st) = self.compressible.as_deref_mut() {
                st.device.rows = false;
            }
            return Ok(false);
        }
        let storage = match self.density_time {
            Some((a, dt)) => AllSpeedStorage::Step(a[0] / dt),
            None => match self.local_step_storage_buf() {
                Some(l) => AllSpeedStorage::Local(l),
                None => AllSpeedStorage::None,
            },
        };
        let inv_p = self.all_speed_inv_p()?;
        let shock_k = self.all_speed_shock_k()?;
        let open = self.all_speed_open()?;
        let b = self.all_speed_bufs()?;
        // a deforming mesh: the rows take the flux relative to the moving
        // faces, 1·ṁ + (−1)·ρ_f Ḟ_f as in `Flow::grid_relative` (in an own
        // array: the convecting flux of a caller stays)
        let carried = match self.grid.as_deref().and_then(|g| g.flux) {
            Some((grid_flux, _)) => {
                self.dev.lincomb(b.carried, 1.0, m, -1.0, grid_flux)?;
                b.carried
            }
            None => m,
        };
        let dominance = self.dev.all_speed(AllSpeedOp::Rows {
            flux: carried,
            inv_p,
            storage,
            shock_k,
            open,
            val: pval,
            ratio: b.ratio,
        })?;
        self.dev.copy(m, b.flux)?;
        if let Some(st) = self.compressible.as_deref_mut() {
            st.flux.clear();
            st.relative = None;
            st.dominance = dominance;
            st.device.rows = true;
        }
        Ok(true)
    }

    /// [`Flow::compressible_fluxes_of`] on the device, after rows on the
    /// device; `false` when the host loop has to take it.
    pub(super) fn all_speed_fluxes_device(&mut self, dp: Buf) -> Result<bool> {
        if !self.all_speed_on_device()
            || !self
                .compressible
                .as_deref()
                .is_some_and(|st| st.device.rows)
        {
            return Ok(false);
        }
        let inv_p = self.all_speed_inv_p()?;
        let shock = match self.all_speed_shock_k()? {
            Some(k) => match self.all_speed_shock_flux()? {
                Some(f) => Some((k, f)),
                // (the host's shock flux is not of every interior face:
                // the host loop)
                None => return Ok(false),
            },
            None => None,
        };
        let open = self.all_speed_open()?;
        let b = self.all_speed_bufs()?;
        let carried = self.grid.as_deref().and_then(|g| g.flux).map(|_| b.carried);
        self.dev.all_speed(AllSpeedOp::Fluxes {
            flux: b.flux,
            inv_p,
            pc: dp,
            shock,
            open,
            mc: self.w.mc,
            carried,
        })?;
        // the host keeps the shock flux of the faces (restart, step back)
        if let Some((_, f)) = shock {
            let v = self.dev.download(f)?;
            if let Some(sh) = self
                .compressible
                .as_deref_mut()
                .and_then(|st| st.shock.as_mut())
            {
                sh.flux = v[..self.disc.n_interior].to_vec();
            }
        }
        Ok(true)
    }

    /// [`Flow::compressible_open_faces`] on the device.
    pub(super) fn all_speed_open_faces_device(&mut self, cf: Buf) -> Result<bool> {
        if !self.all_speed_on_device() {
            return Ok(false);
        }
        if let Some(open) = self.all_speed_open()? {
            self.dev
                .all_speed(AllSpeedOp::OpenCoefficient { open, cf })?;
        }
        Ok(true)
    }

    /// [`Flow::compressible_open_correction`] on the device.
    pub(super) fn all_speed_open_correction_device(&mut self, set: bool) -> Result<bool> {
        if !self.all_speed_on_device() {
            return Ok(false);
        }
        let out = self.w.zero_boundary;
        match self.all_speed_open()? {
            Some(open) if set => {
                self.dev.all_speed(AllSpeedOp::OpenCorrection {
                    open,
                    pc: self.w.pc,
                    out,
                })?;
            }
            _ => self.dev.fill(out, 0.0)?,
        }
        Ok(true)
    }

    /// The mass part of the shock flux (the host's per interior face) added
    /// to `m` on the device.
    pub(super) fn all_speed_shock_add_device(&mut self, m: Buf) -> Result<bool> {
        if !self.all_speed_on_device() {
            return Ok(false);
        }
        let (Some(k), Some(flux)) = (self.all_speed_shock_k()?, self.all_speed_shock_flux()?)
        else {
            return Ok(false);
        };
        self.dev.all_speed(AllSpeedOp::ShockAdd { k, flux, m })?;
        Ok(true)
    }

    /// `b` −= `factor` × the shock flux on the device.
    pub(super) fn all_speed_shock_memory_device(&mut self, b: Buf, factor: f64) -> Result<bool> {
        if !self.all_speed_on_device() {
            return Ok(false);
        }
        let Some(flux) = self.all_speed_shock_flux()? else {
            return Ok(false);
        };
        self.dev
            .all_speed(AllSpeedOp::ShockMemory { flux, s: factor, b })?;
        Ok(true)
    }

    /// The cell density before a density refresh, kept on the device
    /// (`None`: the host keeps it).
    pub(super) fn all_speed_density_before(&mut self) -> Result<Option<Buf>> {
        if !self.all_speed_on_device() {
            return Ok(None);
        }
        let b = self.all_speed_bufs()?;
        let rho = self.dev.material_bufs().rho;
        self.dev.copy(rho, b.before)?;
        Ok(Some(b.before))
    }

    /// [`Flow::compressible_momentum`] on the device with the density
    /// `before` of [`Flow::all_speed_density_before`].
    pub(super) fn all_speed_momentum_device(
        &mut self,
        before: Buf,
        a0: f64,
        dt: f64,
    ) -> Result<()> {
        self.dev.all_speed(AllSpeedOp::Momentum {
            a0,
            dt,
            dc: self.w.dc,
            before,
            u: self.f.u,
        })?;
        Ok(())
    }
}

/// The density refresh of the all-speed form on the device (GPU plan G1c).
impl Flow {
    /// The density refresh tests its face densities on the device: one
    /// rank, a mesh at rest, no face above the Mach number of the
    /// upwind-biased face density at the last refresh (a run with such
    /// faces downloads the mass flux for the reconstruction anyway). On a
    /// deforming mesh the test takes the flux relative to the faces, with
    /// the face densities of this refresh (G3).
    pub(crate) fn face_density_test_on_device(&self) -> bool {
        self.all_speed_on_device()
            && self
                .grid
                .as_deref()
                .is_none_or(|g| g.rate_buf.is_some() || g.rate.is_empty())
            && self
                .compressible
                .as_deref()
                .is_some_and(|st| st.upwind_faces == 0)
    }

    /// Whether a face is above the Mach number `limit` (on the device, with
    /// the face densities of the device and the speed of sound `sound` per
    /// cell): only the answer crosses to the host, not the mass flux.
    pub(super) fn all_speed_mach_any(&mut self, sound: &[f64], limit: f64) -> Result<bool> {
        let b = self.all_speed_bufs()?;
        self.dev.upload(b.sound, sound)?;
        // a deforming mesh (stage AS4): the flux relative to the moving
        // faces, ṁ − ρ_f Ḟ_f with the face densities of this refresh on the
        // device (1·ṁ + (−1)·(1·Ḟ_f)·ρ_f: the bits of the host's ṁ − ρ_f Ḟ_f;
        // the absolute flux before the volume rates of a step, as there)
        let nf = self.disc.n_faces;
        let flux = match self.grid.as_deref() {
            Some(g) if g.rate.len() == nf => {
                let r = g.rate_buf.context("the volume rates on the device")?;
                let rho_face = self.dev.material_bufs().rho_face;
                self.dev.product(b.test_grid, 1.0, r, rho_face)?;
                self.dev
                    .lincomb(b.test_relative, 1.0, self.f.mass_flux, -1.0, b.test_grid)?;
                b.test_relative
            }
            _ => self.f.mass_flux,
        };
        let largest = self.dev.all_speed(AllSpeedOp::Mach {
            flux,
            sound: b.sound,
            limit,
            out: b.mach,
        })?;
        Ok(largest > 0.0)
    }

    /// The temperature per boundary face of the energy equation,
    /// T_b = a T_P + b, computed on the device (one rank, a mesh at rest,
    /// no conjugate regions): only T_b crosses to the host, not a, b and T
    /// (`None` where the host takes it).
    pub(crate) fn all_speed_boundary_temperature(&mut self) -> Result<Option<Vec<f64>>> {
        if !self.all_speed_on_device() || self.cht.is_some() {
            return Ok(None);
        }
        let Some((t, a, bb)) = self.scalars.as_ref().and_then(|s| s.energy_boundary_bufs()) else {
            return Ok(None);
        };
        let nb = self.disc.n_faces - self.disc.n_interior;
        if nb == 0 {
            return Ok(Some(Vec::new()));
        }
        let b = self.all_speed_bufs()?;
        self.dev.all_speed(AllSpeedOp::BoundaryTemperature {
            a,
            b: bb,
            t,
            out: b.tb,
        })?;
        let mut v = self.dev.download(b.tb)?;
        v.truncate(nb);
        Ok(Some(v))
    }

    /// Keeps the pressure per cell that the positivity downloaded, for the
    /// pressure factor of the same density refresh (one rank).
    pub(crate) fn keep_refresh_pressure(&mut self, p: Option<Vec<f64>>) {
        if let Some(st) = self.compressible.as_deref_mut() {
            st.device.pressure = p.filter(|_| self.dev.comm().is_none());
        }
    }

    /// The pressure that [`Flow::keep_refresh_pressure`] kept (taken).
    pub(super) fn kept_refresh_pressure(&mut self) -> Option<Vec<f64>> {
        self.compressible
            .as_deref_mut()
            .and_then(|st| st.device.pressure.take())
    }

    /// The mass part of the shock flux in the face coefficients on the
    /// device: `w.cp` += k ρ̄ and `w.cn` −= k ρ̄ on the faces whose `kr`
    /// is not zero (the arithmetic of the host loop); `false` where the
    /// host takes it.
    pub(super) fn all_speed_shock_coefficients(&mut self, kr: &[f64]) -> Result<bool> {
        let ni = self.disc.n_interior;
        if !self.all_speed_on_device() || kr.len() != ni || ni == 0 {
            return Ok(false);
        }
        let b = self.all_speed_bufs()?;
        self.dev.upload(b.shock_kr, kr)?;
        for op in [
            AllSpeedOp::FacesAdd {
                only: Some(b.shock_kr),
                x: b.shock_kr,
                out: self.w.cp,
            },
            AllSpeedOp::FacesSubtract {
                only: Some(b.shock_kr),
                x: b.shock_kr,
                out: self.w.cn,
            },
        ] {
            self.dev.all_speed(op)?;
        }
        Ok(true)
    }
}

/// The face loop of the source of the total energy on the device (GPU
/// plan G1d).
impl Flow {
    /// The face loop of the energy source runs on the device: one rank, a
    /// mesh at rest, no conjugate regions, no real gas (its departure of
    /// the enthalpy stays on the host).
    pub(crate) fn energy_source_on_device(&self) -> bool {
        self.all_speed_on_device()
            && self.cht.is_none()
            && self.density.as_deref().is_some_and(|d| d.cubic().is_none())
    }

    fn energy_bufs(&mut self) -> Result<EnergyBufs> {
        if let Some(b) = self.compressible.as_deref().and_then(|st| st.device.energy) {
            return Ok(b);
        }
        let d = &self.disc;
        let (nc, nf, ni) = (d.n_cells, d.n_faces, d.n_interior);
        let nb = nf - ni;
        let b = EnergyBufs {
            kc: self.dev.alloc(nc)?,
            grad: Buf3 {
                x: self.dev.alloc(nc)?,
                y: self.dev.alloc(nc)?,
                z: self.dev.alloc(nc)?,
            },
            phi: self.dev.alloc(nc)?,
            out: self.dev.alloc(nf.max(1))?,
            into: self.dev.alloc(ni.max(1))?,
            parts: self.dev.alloc((2 * nb).max(1))?,
            q: self.dev.alloc(nc)?,
        };
        if let Some(st) = self.compressible.as_deref_mut() {
            st.device.energy = Some(b);
        }
        Ok(b)
    }

    /// The parts of the faces of the energy source on the device, with the
    /// convecting mass fluxes `conv`: the sum per cell of the viscous work
    /// and of the kinetic energy carried by the flux (W), the viscous work
    /// and −ṁ K_f per boundary face, and K per cell when `kinetic` (each
    /// the bits of the host loop). Only these cross to the host; `None`
    /// where the host takes the loop.
    pub(crate) fn energy_source_faces(
        &mut self,
        conv: Buf,
        kinetic: bool,
    ) -> Result<Option<EnergyFaces>> {
        use foehncraft_kernels::allspeed as a;
        if !self.energy_source_on_device() {
            return Ok(None);
        }
        let Some(limiter) = self.compressible.as_deref().map(|st| st.limiter) else {
            return Ok(None);
        };
        let second = self.settings.energy.scheme != foehncraft_fv::solver::Scheme::Upwind;
        let e = self.energy_bufs()?;
        let b = AllSpeedEnergyBufs {
            u: self.f.u,
            ub: self.f.ub,
            grad_u: self.f.grad_u,
            mu: self.dev.face_viscosity(),
            flux: conv,
            kc: e.kc,
            grad: e.grad,
            phi: e.phi,
            out: e.out,
            into: e.into,
            parts: e.parts,
            q: e.q,
        };
        let code = match limiter {
            super::Limiter::None => a::LIMIT_NONE,
            super::Limiter::Venkatakrishnan => a::LIMIT_VENKATAKRISHNAN,
            super::Limiter::BarthJespersen => a::LIMIT_BARTH_JESPERSEN,
        };
        let op = |stage: u64, eps2: f64| AllSpeedOp::Energy {
            stage,
            second,
            limiter: code,
            eps2,
            b,
        };
        self.dev.all_speed(op(a::ENERGY_KINETIC, 0.0))?;
        if second {
            // ε of Venkatakrishnan's function from the domain range of K
            // (a block reduction: only the two values cross)
            let eps2 = if code == a::LIMIT_VENKATAKRISHNAN {
                let (lo, hi) = self.dev.min_max(e.kc)?;
                (super::LIMITER_K * (hi - lo)).powi(2)
            } else {
                0.0
            };
            self.dev.all_speed(op(a::ENERGY_RECONSTRUCT, eps2))?;
        }
        self.dev.all_speed(op(a::ENERGY_FACES, 0.0))?;
        self.dev.all_speed(op(a::ENERGY_CELLS, 0.0))?;
        let nc = self.disc.n_cells;
        let nb = self.disc.n_faces - self.disc.n_interior;
        let mut q = self.dev.download(e.q)?;
        q.truncate(nc);
        let mut parts = if nb > 0 {
            self.dev.download(e.parts)?
        } else {
            Vec::new()
        };
        parts.truncate(2 * nb);
        let kinetic_flow = parts.split_off(nb.min(parts.len()));
        let kc = if kinetic {
            let mut k = self.dev.download(e.kc)?;
            k.truncate(nc);
            Some(k)
        } else {
            None
        };
        Ok(Some(EnergyFaces {
            q,
            viscous_work: parts,
            kinetic_flow,
            kc,
        }))
    }
}

/// What [`Flow::energy_source_faces`] brings to the host.
pub(crate) struct EnergyFaces {
    /// The parts of the faces per cell (W).
    pub(crate) q: Vec<f64>,
    /// The viscous work per boundary face (W).
    pub(crate) viscous_work: Vec<f64>,
    /// −ṁ K_f per boundary face (W).
    pub(crate) kinetic_flow: Vec<f64>,
    /// K per cell (when asked).
    pub(crate) kc: Option<Vec<f64>>,
}
