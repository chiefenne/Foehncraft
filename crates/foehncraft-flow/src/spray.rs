//! The sprays of a flow case (L12, SP1): the `[spray]` table checks, the gas
//! seen by the parcels, and the output of a run.
//!
//! One-way in this version (D240 to D246): the parcels feel the gas of the
//! last time step, the gas does not feel them. The parcel layer itself is
//! the crate `foehncraft-particles`.

use crate::bc::BoundaryCondition;
use crate::case::FlowCase;
use crate::device::Buf;
use crate::diag::{self, Diagnostic};
use crate::simplec::Solution;
use anyhow::Result;
use foehncraft_core::exact::ExactSumIter as _;
use foehncraft_mesh::Mesh;
use foehncraft_mesh::geometry::Geometry;
use foehncraft_particles::{BoundaryMode, BoundaryRule, Gas, GasState, SpraySection};

fn err(code: &'static str, key: &str, message: String) -> anyhow::Error {
    diag::err(Diagnostic::new(code, message).key(key))
}

/// Reads the spray file of `[spray] include` and checks the values (SPR001).
pub fn load(s: &mut SpraySection) -> Result<()> {
    s.load()
        .map_err(|e| err(diag::SPRAY_CONFIG, "spray", format!("{e:#}")))
}

/// True when the case has parcels: injectors, or a fog that hands its
/// large droplets over to parcels (fog track C3, D400).
pub fn parcels(case: &FlowCase) -> bool {
    !case.spray.is_empty() || crate::fog::hands_over(case)
}

/// The checks of the `[spray]` table against the rest of the case.
pub fn validate(case: &FlowCase) -> Result<()> {
    let s = &case.spray;
    if !parcels(case) {
        return Ok(());
    }
    if s.dispersion != foehncraft_particles::Dispersion::None && case.turbulence.is_laminar() {
        return Err(err(
            diag::SPRAY_CONFIG,
            "spray.dispersion",
            "[spray] dispersion needs a turbulence model ([turbulence] model): a laminar gas has \
             no k and ε for the eddies"
                .into(),
        ));
    }
    match (&case.time, &s.steady) {
        (Some(_), Some(_)) => {
            return Err(err(
                diag::SPRAY_STEADY,
                "spray.steady",
                "[spray.steady] is the steady spray mode (D260): a case with [time] runs the \
                 parcels in time; leave out one of the two"
                    .into(),
            ));
        }
        (Some(_), None) => {
            for i in &s.injectors {
                if !(i.parcels_per_second.is_finite() && i.parcels_per_second > 0.0) {
                    return Err(err(
                        diag::SPRAY_CONFIG,
                        "spray.injector",
                        format!(
                            "[[spray.injector]] {}: parcels_per_second must be positive in a \
                             transient case",
                            i.name
                        ),
                    ));
                }
            }
        }
        (None, _) => {
            // the steady mode (D260 (6)): a mass flow that changes in
            // time has no steady state
            for i in &s.injectors {
                if i.start != 0.0 || i.end.is_some() {
                    return Err(err(
                        diag::SPRAY_STEADY,
                        "spray.injector",
                        format!(
                            "[[spray.injector]] {}: start and end have no meaning in a steady \
                             case (D260): the injector's mass flow must not change in time",
                            i.name
                        ),
                    ));
                }
            }
            if case.fluid_view.is_some() {
                return Err(err(
                    diag::SPRAY_UNSUPPORTED,
                    "spray",
                    "the steady spray mode does not work with solid regions (conjugate heat \
                     transfer) in this version"
                        .into(),
                ));
            }
            if s.coupling.two_way()
                && case.solver.algorithm(false) == crate::simplec::Algorithm::Coupled
            {
                return Err(err(
                    diag::SPRAY_UNSUPPORTED,
                    "spray.coupling",
                    "the steady spray mode with two-way coupling needs SIMPLE or SIMPLEC \
                     ([solver] algorithm), not the coupled algorithm, in this version"
                        .into(),
                ));
            }
        }
    }
    // the vapour of the include file is known once it is read: `create`
    // checks it again
    if s.evaporation.on() && (s.liquid.vapour.is_some() || s.include.is_none()) {
        check_evaporation(case)?;
    }
    if !case.mrf.is_empty() || !case.sliding.is_empty() {
        return Err(err(
            diag::SPRAY_UNSUPPORTED,
            "spray",
            "[spray] with [[mrf]] or [[sliding]] is not available in this version (parcels in \
             turning zones follow with SP8)"
                .into(),
        ));
    }
    for (name, b) in &case.boundary {
        if matches!(b, BoundaryCondition::Periodic { .. }) {
            return Err(err(
                diag::SPRAY_UNSUPPORTED,
                &format!("boundary.{name}"),
                format!(
                    "[spray] with the periodic boundary {name} is not available in this version"
                ),
            ));
        }
    }
    if s.displaces_gas()
        && case
            .energy
            .as_ref()
            .is_none_or(|e| e.density != crate::density::DensityModel::Variable)
    {
        return Err(err(
            diag::SPRAY_CONFIG,
            "spray.coupling.liquid_volume",
            "[spray.coupling] liquid_volume = \"displaces-gas\" and [spray.dense] need [energy] \
             density = \"variable\": the room of the parcels enters through the density of the gas"
                .into(),
        ));
    }
    if s.coupling.two_way() {
        let refuse = |what: &str| {
            Err(err(
                diag::SPRAY_UNSUPPORTED,
                "spray.coupling",
                format!("two-way spray coupling does not work with {what} in this version"),
            ))
        };
        if case.fluid_view.is_some() {
            return refuse("solid regions (conjugate heat transfer)");
        }
        if case.time.is_some() && case.solver.algorithm(true) != crate::simplec::Algorithm::Piso {
            return refuse("a transient algorithm other than PISO");
        }
    }
    for name in s.boundary.keys() {
        if !case.boundary.contains_key(name) {
            return Err(err(
                diag::SPRAY_CONFIG,
                &format!("spray.boundary.{name}"),
                format!("[spray.boundary.{name}]: the case has no boundary of that name"),
            ));
        }
    }
    Ok(())
}

/// The checks of an evaporating spray (SP4, SP5) against the rest of the
/// case.
fn check_evaporation(case: &FlowCase) -> Result<()> {
    let s = &case.spray;
    let key = "spray.evaporation";
    let Some(v) = s.liquid.vapour.as_ref() else {
        return Err(err(
            diag::SPRAY_CONFIG,
            key,
            "[spray.evaporation] needs [spray.liquid] vapour, the species the liquid \
                 evaporates into (for water \"H2O\")"
                .into(),
        ));
    };
    if case.energy.is_none() {
        return Err(err(
            diag::SPRAY_CONFIG,
            key,
            "[spray.evaporation] needs the energy equation ([energy]): the droplets \
                 evaporate by the heat of the gas"
                .into(),
        ));
    }
    let Some(sec) = case.species.as_ref() else {
        return Err(err(
            diag::SPRAY_CONFIG,
            key,
            format!(
                "[spray.evaporation] needs the vapour as a species of the gas: [species] \
                     names = [\"{v}\", \"O2\", \"N2\"] (the closure species last)"
            ),
        ));
    };
    let pos = sec.names.iter().position(|n| n == v);
    if pos.is_none() || pos == Some(sec.names.len() - 1) {
        return Err(err(
            diag::SPRAY_CONFIG,
            "spray.liquid.vapour",
            format!(
                "[spray.liquid] vapour = \"{v}\" must be a transported species of \
                     [species] names, not the closure species (the last one)"
            ),
        ));
    }
    if case.energy.as_ref().is_some_and(|e| {
        e.thermodynamic_pressure == crate::density::ThermodynamicPressure::ClosedVolume
    }) {
        return Err(err(
            diag::SPRAY_UNSUPPORTED,
            key,
            "evaporation in a closed volume (thermodynamic_pressure = \"closed-volume\") \
                 is not available in this version: p₀ would have to follow the mass the \
                 vapour adds"
                .into(),
        ));
    }
    if case.fluid_view.is_some() {
        return Err(err(
            diag::SPRAY_UNSUPPORTED,
            key,
            "evaporating sprays with solid regions (conjugate heat transfer) are not \
                 available in this version"
                .into(),
        ));
    }
    Ok(())
}

/// What each boundary of the mesh does to a parcel: the choice of
/// `[spray.boundary.<name>]`, else by the boundary condition (walls:
/// `wall_mode`; slip walls, symmetry planes and wedge sides: mirror;
/// everything else lets the parcel leave).
pub fn rules(case: &FlowCase, mesh: &Mesh) -> Vec<BoundaryRule> {
    let s = &case.spray;
    mesh.boundaries
        .iter()
        .map(|b| {
            let own = s.boundary.get(&b.name);
            let default = match case.boundary.get(&b.name) {
                Some(BoundaryCondition::Wall { .. }) => s.wall_mode,
                Some(
                    BoundaryCondition::SlipWall
                    | BoundaryCondition::Symmetry
                    | BoundaryCondition::Wedge,
                ) => BoundaryMode::Mirror,
                _ => BoundaryMode::Escape,
            };
            BoundaryRule {
                mode: own.and_then(|o| o.mode).unwrap_or(default),
                e_normal: own
                    .and_then(|o| o.restitution_normal)
                    .unwrap_or(s.restitution_normal),
                e_tangential: own
                    .and_then(|o| o.restitution_tangential)
                    .unwrap_or(s.restitution_tangential),
            }
        })
        .collect()
}

/// The gravity vector of the case (zero without `[gravity]`).
pub fn gravity(case: &FlowCase) -> [f64; 3] {
    case.gravity.as_ref().map_or([0.0; 3], |g| g.vector)
}

/// The gas of a flow solution as the parcels see it: the velocity of the
/// cell with its least-squares gradient (D117 (2)), the cell density and
/// the viscosity.
pub struct FlowGas<'a> {
    /// The fields of the gas.
    pub fields: GasFields<'a>,
    /// The geometry of the mesh.
    pub geo: &'a Geometry,
    /// The gas temperature and properties per cell, with the energy
    /// equation (SP2b).
    pub heat: Option<&'a GasHeat>,
    /// The vapour of the liquid per cell (evaporation, SP4, SP5).
    pub vapour: Option<&'a GasVapour>,
}

/// The gas of the cells at rest, for the saturation limiter of a pass
/// whose parcels the device tracked (GPU plan G8): the density, the
/// temperature and the vapour of the cell; no velocity and no turbulence,
/// which the limiter does not read.
struct StillGas<'a> {
    phys: &'a crate::simplec::Physics,
    heat: Option<&'a GasHeat>,
    vapour: Option<&'a GasVapour>,
}

impl Gas for StillGas<'_> {
    fn at(&self, cell: usize, _x: [f64; 3]) -> GasState {
        let mut g = GasState::isothermal([0.0; 3], self.phys.gas_density_at(cell), self.phys.mu);
        g.void = self.phys.gas_fraction.as_ref().map_or(1.0, |e| e[cell]);
        if let Some(h) = self.heat {
            g.t = h.t[cell];
            g.cp = h.cp[cell];
            g.k = h.k[cell];
        }
        if let Some(v) = self.vapour {
            g.y_v = v.y[cell];
            g.p0 = v.p0;
            g.m_gas = v.m_gas[cell];
            g.diff = v.diff[cell];
        }
        g
    }
}

/// The fields of the gas that the parcels read (GPU plan G8): the cell
/// velocity with its gradient, k and the second variable of the turbulence
/// model, and the density and viscosity of the physics. A view of a whole
/// host state ([`GasFields::of`]) or of the few fields a parcel pass
/// copies from the device ([`PassGas`]).
#[derive(Clone, Copy)]
pub struct GasFields<'a> {
    /// Cell velocity.
    pub u: &'a foehncraft_fv::disc::Soa3,
    /// Its gradient.
    pub grad_u: &'a [foehncraft_fv::disc::Soa3; 3],
    /// k per cell, ω or ε per cell, and whether the second is ε (the k-ε
    /// family); `None` without a turbulence model.
    pub turbulence: Option<(&'a [f64], &'a [f64], bool)>,
    /// The physics.
    pub phys: &'a crate::simplec::Physics,
}

impl<'a> GasFields<'a> {
    /// The fields of the host state of `sol`.
    pub fn of(sol: &'a Solution<'a>) -> Self {
        Self {
            u: &sol.state.u,
            grad_u: &sol.state.grad_u,
            turbulence: sol
                .state
                .turbulence
                .as_ref()
                .map(|t| (&t.k[..], &t.omega[..], t.epsilon)),
            phys: &sol.phys,
        }
    }
}

/// The gas of a parcel pass inside a time step (GPU plan G8): the fields
/// the parcels read copied from the device, and nothing else of the host
/// state (no pressure, limiters, boundary values, scalars or wall data).
pub struct PassGas {
    u: foehncraft_fv::disc::Soa3,
    grad_u: [foehncraft_fv::disc::Soa3; 3],
    turbulence: Option<(Vec<f64>, Vec<f64>, bool)>,
    /// The face mass fluxes (for the inflow of the saturation limiter,
    /// D253); empty unless asked for.
    pub mass_flux: Vec<f64>,
    /// The physics.
    pub phys: crate::simplec::Physics,
}

impl PassGas {
    /// The gas of the current iterate of `fl`; with `flux` also the face
    /// mass fluxes.
    pub fn of(fl: &mut crate::simplec::Flow, flux: bool) -> Result<Self> {
        let f = fl.f;
        let mut v3 = |b: crate::device::Buf3| -> Result<foehncraft_fv::disc::Soa3> {
            Ok(foehncraft_fv::disc::Soa3 {
                x: fl.dev.download(b.x)?,
                y: fl.dev.download(b.y)?,
                z: fl.dev.download(b.z)?,
            })
        };
        let u = v3(f.u)?;
        let grad_u = [v3(f.grad_u[0])?, v3(f.grad_u[1])?, v3(f.grad_u[2])?];
        let turbulence = match fl.turbulence.as_ref() {
            Some(t) => Some(t.k_and_second(fl.dev.as_mut())?),
            None => None,
        };
        let mass_flux = if flux {
            fl.dev.download(f.mass_flux)?
        } else {
            Vec::new()
        };
        Ok(Self {
            u,
            grad_u,
            turbulence,
            mass_flux,
            phys: fl.physics(),
        })
    }

    /// The view the parcels read.
    pub fn fields(&self) -> GasFields<'_> {
        GasFields {
            u: &self.u,
            grad_u: &self.grad_u,
            turbulence: self
                .turbulence
                .as_ref()
                .map(|(k, w, eps)| (&k[..], &w[..], *eps)),
            phys: &self.phys,
        }
    }
}

/// How the gas of a case carries the vapour of the liquid (SP4): the
/// species field, the diffusivity model and the operating pressure.
#[derive(Debug, Clone)]
pub struct VapourLink {
    /// The species (`H2O`).
    pub name: String,
    /// Its index in `[species] names`.
    pub index: usize,
    /// Its scalar field (`Y_H2O`).
    pub field: String,
    /// ρ D = λ/(c_p Le) (`diffusion = "lewis"`), else μ/Sc.
    pub lewis: bool,
    /// Sc or Le of the vapour.
    pub number: f64,
    /// The operating pressure (Pa): p₀ of a constant thermodynamic
    /// pressure.
    pub p_op: f64,
}

impl VapourLink {
    /// The link of `case`, when its droplets evaporate.
    pub fn of(case: &FlowCase) -> Option<Self> {
        let s = &case.spray;
        if !parcels(case) || !s.evaporation.on() {
            return None;
        }
        let name = s.liquid.vapour.clone()?;
        let sec = case.species.as_ref()?;
        let index = sec.names.iter().position(|n| *n == name)?;
        let lewis = sec.diffusion == crate::species::DiffusionModel::Lewis;
        let number = if lewis {
            sec.lewis.of(&name, 1.0)
        } else {
            sec.schmidt.of(&name, 0.7)
        };
        Some(Self {
            field: crate::species::field_name(&name),
            name,
            index,
            lewis,
            number,
            p_op: case.fluid.operating_pressure.unwrap_or(101_325.0),
        })
    }
}

/// The vapour of the gas per cell as the evaporating parcels see it (SP4).
#[derive(Debug, Clone, Default)]
pub struct GasVapour {
    /// Vapour mass fraction.
    pub y: Vec<f64>,
    /// Molar mass of the gas without the vapour (kg/mol).
    pub m_gas: Vec<f64>,
    /// Diffusivity of the vapour (m²/s).
    pub diff: Vec<f64>,
    /// The thermodynamic pressure p₀ (Pa).
    pub p0: f64,
}

impl GasVapour {
    /// The vapour of the flow `fl` by `link`, with the gas properties of
    /// `heat` (`None` without species or energy equation).
    pub fn of(
        fl: &mut crate::simplec::Flow,
        link: &VapourLink,
        heat: Option<&GasHeat>,
    ) -> Result<Option<Self>> {
        let phys = fl.physics();
        let Some(sc) = fl.scalars.as_ref() else {
            return Ok(None);
        };
        Self::from_parts(
            sc,
            fl.dev.as_mut(),
            &phys,
            fl.density.as_deref(),
            link,
            heat,
        )
    }

    /// As [`GasVapour::of`] from the parts of a flow.
    pub fn from_parts(
        sc: &crate::scalar::Scalars,
        dev: &mut dyn crate::device::FlowDevice,
        phys: &crate::simplec::Physics,
        density: Option<&crate::density::Variable>,
        link: &VapourLink,
        heat: Option<&GasHeat>,
    ) -> Result<Option<Self>> {
        let Some(heat) = heat else {
            return Ok(None);
        };
        let Some(sp) = sc.species() else {
            return Ok(None);
        };
        let Some(y) = sc.field_values(dev, &link.field)? else {
            return Ok(None);
        };
        let Some(mv) = sp.res.data.get(link.index).map(|d| d.molar_mass) else {
            return Ok(None);
        };
        let n = y.len().min(sp.cell.len());
        let mut m_gas = Vec::with_capacity(n);
        let mut diff = Vec::with_capacity(n);
        for (c, &yc) in y.iter().enumerate().take(n) {
            let yv = yc.clamp(0.0, 1.0 - 1e-9);
            // 1/M = Y_v/M_v + (1 − Y_v)/M_g
            let inv = 1.0 / sp.cell[c].molar_mass - yv / mv;
            m_gas.push(if inv > 0.0 {
                (1.0 - yv) / inv
            } else {
                sp.cell[c].molar_mass
            });
            let rho = phys.gas_density_at(c);
            diff.push(if link.lewis {
                heat.k[c] / (rho * heat.cp[c] * link.number)
            } else {
                phys.mu / (rho * link.number)
            });
        }
        let p0 = density.map_or(link.p_op, |d| d.p0);
        Ok(Some(Self { y, m_gas, diff, p0 }))
    }

    /// The vapour for a parcel pass on the device of `fl` (GPU plan G8):
    /// the buffer of the species equation of `link`, which these values
    /// were read from, and what the host made of it. `None` when the
    /// values do not cover the cells of the flow.
    pub(crate) fn job(
        &self,
        fl: &crate::simplec::Flow,
        link: &VapourLink,
    ) -> Option<crate::device::ParcelVapour<'_>> {
        let y = fl.scalars.as_ref()?.field_phi(&link.field)?;
        (self.m_gas.len() == fl.disc.n_cells).then_some(crate::device::ParcelVapour {
            y,
            m_gas: &self.m_gas,
            diff: &self.diff,
            p0: self.p0,
        })
    }
}

/// The gas per cell for the heat exchange of the parcels (SP2b).
#[derive(Debug, Clone, Default)]
pub struct GasHeat {
    /// Temperature (K).
    pub t: Vec<f64>,
    /// Specific heat (J/(kg K)).
    pub cp: Vec<f64>,
    /// Thermal conductivity (W/(m K)).
    pub k: Vec<f64>,
}

impl GasHeat {
    /// The gas of the energy equation of `fl`, if it has one.
    pub fn of(fl: &mut crate::simplec::Flow) -> Result<Option<Self>> {
        let Some(sc) = fl.scalars.as_ref() else {
            return Ok(None);
        };
        Ok(sc
            .energy_gas(fl.dev.as_mut())?
            .map(|(t, cp, k)| Self { t, cp, k }))
    }
}

/// The gas of the heat exchange for a parcel pass (GPU plan G8): for the
/// tracking kernel on the device the buffer of the temperature with the
/// properties of the cells, when these do not follow the temperature (no
/// copy of a field); else, and for the parcels of the general tracker,
/// the host copy [`GasHeat`].
pub(crate) struct PassHeat {
    at_rest: Option<(crate::device::Buf, Vec<f64>, Vec<f64>)>,
    host: Option<GasHeat>,
    /// The buffer of the temperature on the device of the flow.
    t: Option<crate::device::Buf>,
}

impl PassHeat {
    /// The gas of `fl` for a pass of `sp`; `device` says that the pass
    /// may run on the device of the flow.
    pub(crate) fn of(
        fl: &mut crate::simplec::Flow,
        sp: &foehncraft_particles::Spray,
        device: bool,
    ) -> Result<Self> {
        let nc = fl.disc.n_cells;
        let at_rest = (device && sp.kernel_tracks())
            .then(|| fl.scalars.as_ref().and_then(|sc| sc.energy_gas_at_rest()))
            .flatten()
            .filter(|(_, cp, _)| cp.len() == nc);
        let host = match at_rest {
            Some(_) => None,
            None => GasHeat::of(fl)?,
        };
        let t = fl.scalars.as_ref().and_then(|sc| sc.energy_phi());
        Ok(Self { at_rest, host, t })
    }

    /// The gas for the device.
    pub(crate) fn job(&self) -> Option<crate::device::ParcelHeat<'_>> {
        use crate::device::{ParcelHeat, ParcelTemperature};
        match (&self.at_rest, &self.host) {
            (Some((t, cp, k)), _) => Some(ParcelHeat {
                t: ParcelTemperature::Device(*t),
                cp,
                k,
            }),
            // (the host copy of the temperature was read from that buffer)
            (None, Some(h)) => Some(ParcelHeat {
                t: match self.t {
                    Some(b) => ParcelTemperature::Device(b),
                    None => ParcelTemperature::Host(&h.t),
                },
                cp: &h.cp,
                k: &h.k,
            }),
            (None, None) => None,
        }
    }

    /// Fetches the host copy, if the pass has none yet.
    pub(crate) fn fetch(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        if self.host.is_none() {
            self.host = GasHeat::of(fl)?;
        }
        Ok(())
    }

    /// The host copy.
    pub(crate) fn host(&self) -> Option<&GasHeat> {
        self.host.as_ref()
    }

    /// The gas temperature at `cells`, in their order; `None` without an
    /// energy equation.
    pub(crate) fn at(
        &self,
        fl: &mut crate::simplec::Flow,
        cells: &[u32],
    ) -> Result<Option<Vec<f64>>> {
        Ok(match (&self.host, &self.at_rest) {
            (Some(h), _) => Some(cells.iter().map(|&c| h.t[c as usize]).collect()),
            (None, Some((t, ..))) => fl.dev.gather_many(&[*t], cells)?.pop(),
            (None, None) => None,
        })
    }
}

impl Gas for FlowGas<'_> {
    fn at(&self, cell: usize, x: [f64; 3]) -> GasState {
        let c = self.geo.cell_centroid[cell];
        let d = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
        let mut u = self.fields.u.get(cell);
        for (i, ui) in u.iter_mut().enumerate() {
            let g = self.fields.grad_u[i].get(cell);
            *ui += g[0] * d[0] + g[1] * d[1] + g[2] * d[2];
        }
        let mut g = GasState::isothermal(
            u,
            self.fields.phys.gas_density_at(cell),
            self.fields.phys.mu,
        );
        g.void = (self.fields.phys.gas_fraction.as_ref()).map_or(1.0, |e| e[cell]);
        if let Some(h) = self.heat {
            g.t = h.t[cell];
            g.cp = h.cp[cell];
            g.k = h.k[cell];
        }
        if let Some(v) = self.vapour {
            g.y_v = v.y[cell];
            g.p0 = v.p0;
            g.m_gas = v.m_gas[cell];
            g.diff = v.diff[cell];
        }
        if let Some((k, second, epsilon)) = self.fields.turbulence {
            // the turbulence of the cell for the dispersion (D243): ε of the
            // k-ε family, or ε = β* k ω with β* = C_μ = 0.09 (SST)
            g.tke = k[cell].max(0.0);
            g.eps = if epsilon {
                second[cell]
            } else {
                0.09 * g.tke * second[cell]
            }
            .max(0.0);
        }
        g
    }
}

/// The header of `spray.csv`.
pub fn csv_head(sp: &foehncraft_particles::Spray) -> String {
    let mut h = String::from(
        "step,time,parcels,injected_kg,in_flow_kg,deposited_kg,escaped_kg,\
         lost_kg,lost_parcels,rebounds,substeps,com_x,com_y,com_z,d32_m,t_mean_k",
    );
    for i in &sp.config().injectors {
        let n = &i.name;
        h.push_str(&format!(
            ",{n}.parcels,{n}.in_flow_kg,{n}.penetration_m,{n}.farthest_m"
        ));
        if let Some(e) = &sp.config().ecn {
            for k in 1..=e.plv.len() {
                h.push_str(&format!(",{n}.liquid_length_{k}_m"));
            }
            if sp.evaporates() {
                h.push_str(&format!(",{n}.vapour_penetration_m"));
            }
        }
    }
    if sp.config().coupling.two_way() {
        h.push_str(
            ",passes,coupling_lag,unconverged,gas_force_x,gas_force_y,gas_force_z,\
             gas_power_w,coupling_max,coupling_share,liquid_fraction_max,parcels_per_cell_max,\
             gas_heat_w,coupling_heat_max",
        );
    }
    if sp.evaporates() {
        h.push_str(",evaporated_kg,evaporated_parcels");
        if sp.config().coupling.two_way() {
            h.push_str(
                ",gas_vapour_kg_s,vapour_lag_kg_s,coupling_vapour_max,limiter_cells,limiter_kg_s",
            );
        }
    }
    if sp.config().breakup.on() {
        h.push_str(",child_parcels,rt_breakups");
        if sp.config().breakup.act() {
            h.push_str(",act_children");
        }
    }
    if turbulence_work(sp) {
        h.push_str(",gas_turbulence_w");
    }
    if sp.config().collision.on() {
        h.push_str(
            ",collisions,coalescences,drop_collisions,merged_parcels,collision_capped_cells",
        );
    }
    if sp.config().displaces_gas() {
        h.push_str(",liquid_share_max,liquid_capped_cells");
    }
    if sp.config().dense.is_some() {
        h.push_str(",solids_max,stress_max_pa,collision_loss_j,stress_newton,stress_cg");
    }
    h
}

/// Whether the parcels give their eddies' work to the turbulence (D330).
fn turbulence_work(sp: &foehncraft_particles::Spray) -> bool {
    sp.config().coupling.two_way()
        && sp.config().coupling.turbulence
            == foehncraft_particles::TurbulenceCoupling::DispersionWork
}

/// The sprays in `result.json` (D265, D267).
#[derive(Debug, Clone, serde::Serialize)]
pub struct SpraySummary {
    /// The mass book.
    pub tally: foehncraft_particles::Tally,
    /// Liquid in the flow at the end (kg).
    pub in_flow_kg: f64,
    /// Centre of mass of the liquid in the flow (m).
    pub centre_of_mass: [f64; 3],
    /// Per injector: parcels, liquid, penetration, farthest parcel.
    pub injectors: Vec<foehncraft_particles::InjectorStats>,
    /// Droplet statistics of the parcels in the flow at the end.
    pub in_flow: foehncraft_particles::Stats,
    /// How the numbers are defined.
    pub definitions: &'static str,
    /// The two-way coupling over the run (SP2), if any.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub coupling: Option<CouplingSummary>,
    /// The injector devices (D345): frames, holes and their injectors.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub devices: Vec<DeviceSummary>,
    /// Wet solids (`[spray.wet_solid]`, sugar drying variant A): the
    /// product per boundary that solids left or stuck at, and the wall
    /// hits of sticky particles.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub wet_solids: Vec<WetBoundary>,
}

/// The wet solids at one boundary in `result.json` (sugar drying, A4).
#[derive(Debug, Clone, serde::Serialize)]
pub struct WetBoundary {
    /// Boundary name.
    pub boundary: String,
    /// Dry solid that left or stuck here (kg).
    pub solids_kg: f64,
    /// Moisture of it, wet basis (kg water per kg product).
    pub moisture: f64,
    /// Mass-mean temperature of it (K).
    pub temperature_k: f64,
    /// Share of it (by mass) that was sticky.
    pub sticky_fraction: f64,
    /// Mass of particle hits of the boundary (kg, every hit).
    pub hits_kg: f64,
    /// Share of the hits by sticky particles: the wall deposit risk.
    pub sticky_hit_fraction: f64,
    /// Mass of the particles that stuck here (kg; the wall deposit).
    pub deposited_kg: f64,
}

/// The definitions written with the statistics (D265).
pub const DEFINITIONS: &str = "Dpq = (sum N d^p / sum N d^q)^(1/(p-q)) over the droplets N of the \
     parcels; Dv10, Dv50, Dv90: diameters below which 10, 50, 90 % of the liquid mass lies, \
     interpolated in the mass histogram of the datum (log bins in ln d); span = (Dv90 - Dv10) / \
     Dv50; velocities weighted by droplet number (mean, standard deviation) and by mass; at a \
     surface datum every crossing counts (both directions, flux-weighted), in a volume the \
     parcels inside; penetration: distance from the injector within which the share \
     penetration_fraction of the injector's liquid in the flow lies (axial: along the injector \
     axis; radial: straight distance); rates are net (along minus against the datum's \
     direction) over the report interval, the mean rate over the run with the relative \
     standard error of ten batch means of the interval rates";

/// The spray summary at the end of a run.
pub fn summary(sp: &foehncraft_particles::Spray, zone: &[u32]) -> SpraySummary {
    let spec = foehncraft_particles::HistSpec::default();
    SpraySummary {
        tally: sp.tally.clone(),
        in_flow_kg: sp.mass_in_flow(),
        centre_of_mass: sp.centre_of_mass(),
        injectors: sp.injector_stats(),
        in_flow: sp.moments(None, zone).stats(&spec),
        definitions: DEFINITIONS,
        coupling: None,
        devices: Vec::new(),
        wet_solids: wet_boundaries(sp),
    }
}

/// The wet solids per boundary that they reached (left, stuck or hit).
pub fn wet_boundaries(sp: &foehncraft_particles::Spray) -> Vec<WetBoundary> {
    let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
    sp.tally
        .wet
        .iter()
        .zip(sp.boundary_names())
        .filter(|(w, _)| w.solids_kg > 0.0 || w.hits_kg > 0.0)
        .map(|(w, name)| {
            let m = w.solids_kg + w.water_kg;
            WetBoundary {
                boundary: name.clone(),
                solids_kg: w.solids_kg,
                moisture: ratio(w.water_kg, m),
                temperature_k: ratio(w.mass_temperature, m),
                sticky_fraction: ratio(w.sticky_kg, m),
                hits_kg: w.hits_kg,
                sticky_hit_fraction: ratio(w.sticky_hits_kg, w.hits_kg),
                deposited_kg: w.deposited_kg,
            }
        })
        .collect()
}

/// The carrier gas of the evaporation film (D321): the species of the
/// start composition without the vapour `v`, by mass. An expression in the
/// start composition leaves the closure species alone as the carrier.
fn carrier(case: &FlowCase, v: &str) -> Result<Vec<(foehncraft_kernels::species::Species, f64)>> {
    let Some(sec) = case.species.as_ref() else {
        return Ok(Vec::new());
    };
    let res = crate::species::Resolved::of(sec)?;
    let ys = res.mass_fractions(&sec.initial, "species.initial")?;
    let index = |n: &str| res.names.iter().position(|m| m == n);
    let closure = res.names[res.names.len() - 1].clone();
    let numbers: Option<Vec<f64>> = ys.iter().map(|y| y.number()).collect();
    let mut out = Vec::new();
    match numbers {
        Some(ys) => {
            let rest: f64 = ys.iter().sum();
            for (n, y) in res.transported().iter().zip(&ys) {
                if n != v
                    && *y > 0.0
                    && let Some(i) = index(n)
                {
                    out.push((res.data[i], *y));
                }
            }
            if let Some(i) = index(&closure)
                && closure != v
                && rest < 1.0
            {
                out.push((res.data[i], 1.0 - rest));
            }
        }
        None => {
            if let Some(i) = index(&closure) {
                out.push((res.data[i], 1.0));
            }
        }
    }
    Ok(out)
}

/// The warnings SPR010 of injectors far from the device hole they name
/// (D342).
pub(crate) fn device_warnings<F: FnMut(&str)>(
    case: &FlowCase,
    lg: &mut crate::case::Log<F>,
    warnings: &mut Vec<Diagnostic>,
) {
    for m in &case.spray.device_warnings {
        let d = Diagnostic::new(diag::SPRAY_DEVICE, m.clone());
        lg.warn(&format!("{}: {}", d.code, d.message));
        warnings.push(d);
    }
}

/// One device in `result.json` (D345): its frame and holes in case
/// coordinates, and the injectors of each hole.
#[derive(Debug, Clone, serde::Serialize)]
pub struct DeviceSummary {
    /// Name of the device.
    pub name: String,
    /// The mounting point (m).
    pub mount: [f64; 3],
    /// Zero of the azimuth.
    pub e1: [f64; 3],
    /// e₃ × e₁.
    pub e2: [f64; 3],
    /// The injector axis.
    pub axis: [f64; 3],
    /// The surface drawn (`none`, `standard-gasoline`, `standard-diesel`,
    /// `stl`).
    pub geometry: foehncraft_particles::Geometry,
    /// Triangles of the placed surface.
    pub triangles: usize,
    /// The holes.
    pub holes: Vec<DeviceHole>,
}

/// One hole of a [`DeviceSummary`].
#[derive(Debug, Clone, serde::Serialize)]
pub struct DeviceHole {
    /// Name of the hole.
    pub name: String,
    /// Centre of the exit (m).
    pub exit: [f64; 3],
    /// Unit direction of the hole axis.
    pub direction: [f64; 3],
    /// Angle of the hole axis from the device axis (degrees).
    pub polar: f64,
    /// Azimuth of the hole axis about the device axis, from e₁ (degrees).
    pub azimuth: f64,
    /// The injectors that name this hole; empty for a hole that is not in
    /// the domain (the other holes of a sector model).
    pub injectors: Vec<String>,
}

/// A device placed in case coordinates: its summary, its surface and its
/// holes with the length of their lines.
type Placed = (
    DeviceSummary,
    Vec<[[f64; 3]; 3]>,
    Vec<(foehncraft_particles::PlacedHole, f64)>,
);

/// The devices of a case with their placed surfaces.
fn placed_devices(sp: &foehncraft_particles::SpraySection) -> Result<Vec<Placed>> {
    let mut out = Vec::new();
    for d in &sp.devices {
        let f = d.frame()?;
        let holes = d.placed_holes()?;
        let surface = d.surface()?;
        let summary = DeviceSummary {
            name: d.name.clone(),
            mount: f.origin,
            e1: f.e1,
            e2: f.e2,
            axis: f.e3,
            geometry: d.geometry,
            triangles: surface.len(),
            holes: holes
                .iter()
                .map(|h| DeviceHole {
                    name: h.name.clone(),
                    exit: h.exit,
                    direction: h.direction,
                    polar: h.polar,
                    azimuth: h.azimuth,
                    injectors: sp
                        .injectors
                        .iter()
                        .filter(|i| {
                            i.device.as_deref() == Some(&d.name)
                                && i.hole.as_deref() == Some(&h.name)
                        })
                        .map(|i| i.name.clone())
                        .collect(),
                })
                .collect(),
        };
        let glyphs = holes.into_iter().map(|h| {
            let g = d.glyph(&h);
            (h, g)
        });
        out.push((summary, surface, glyphs.collect()));
    }
    Ok(out)
}

/// The devices of `result.json` (D345); empty without devices.
pub fn device_summary(sp: &foehncraft_particles::SpraySection) -> Result<Vec<DeviceSummary>> {
    Ok(placed_devices(sp)?.into_iter().map(|d| d.0).collect())
}

/// Writes `spray/devices.vtu` (D345): the placed surfaces of the devices
/// (triangles), one line per hole along its axis and, per injector that
/// names a hole, the outline of its cone at the end of that line; cell
/// fields `device`, `part` (0 surface, 1 hole axis, 2 cone), `hole` and
/// `injector` (-1 where they do not apply). Returns its path, or `None`
/// without devices. Written once: the devices do not move.
pub fn write_devices(
    sp: &foehncraft_particles::SpraySection,
    out: &std::path::Path,
) -> Result<Option<std::path::PathBuf>> {
    use std::fmt::Write as _;
    let devs = placed_devices(sp)?;
    if devs.is_empty() {
        return Ok(None);
    }
    let mut pts: Vec<[f64; 3]> = Vec::new();
    let mut conn: Vec<usize> = Vec::new();
    let mut offsets: Vec<usize> = Vec::new();
    let mut types: Vec<u8> = Vec::new();
    let mut fields: [Vec<i64>; 4] = Default::default();
    let mut cell = |pts_of: &[[f64; 3]], ty: u8, f: [i64; 4], pts: &mut Vec<[f64; 3]>| {
        for p in pts_of {
            conn.push(pts.len());
            pts.push(*p);
        }
        offsets.push(conn.len());
        types.push(ty);
        for k in 0..4 {
            fields[k].push(f[k]);
        }
    };
    for (di, (s, surface, holes)) in devs.iter().enumerate() {
        let di = di as i64;
        for t in surface {
            cell(t, 5, [di, 0, -1, -1], &mut pts);
        }
        for (hi, (h, len)) in holes.iter().enumerate() {
            let e = h.exit;
            let n = h.direction;
            let tip = [e[0] + len * n[0], e[1] + len * n[1], e[2] + len * n[2]];
            cell(&[e, tip], 3, [di, 1, hi as i64, -1], &mut pts);
            for (ii, inj) in sp.injectors.iter().enumerate() {
                if inj.device.as_deref() != Some(&s.name) || inj.hole.as_deref() != Some(&h.name) {
                    continue;
                }
                // the cone of the injector's half angle about the hole axis
                let a = inj.half_angle.to_radians();
                if a <= 0.0 {
                    continue;
                }
                let r = len * a.tan().min(10.0);
                let mut u = if n[0].abs() < 0.9 {
                    [1.0, 0.0, 0.0]
                } else {
                    [0.0, 1.0, 0.0]
                };
                let d = u[0] * n[0] + u[1] * n[1] + u[2] * n[2];
                u = [u[0] - d * n[0], u[1] - d * n[1], u[2] - d * n[2]];
                let un = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
                u = [u[0] / un, u[1] / un, u[2] / un];
                let w = [
                    n[1] * u[2] - n[2] * u[1],
                    n[2] * u[0] - n[0] * u[2],
                    n[0] * u[1] - n[1] * u[0],
                ];
                let ring: Vec<[f64; 3]> = (0..=36)
                    .map(|k| {
                        let (sn, cs) = (k as f64 * 10f64.to_radians()).sin_cos();
                        [
                            tip[0] + r * (cs * u[0] + sn * w[0]),
                            tip[1] + r * (cs * u[1] + sn * w[1]),
                            tip[2] + r * (cs * u[2] + sn * w[2]),
                        ]
                    })
                    .collect();
                cell(&ring, 4, [di, 2, hi as i64, ii as i64], &mut pts);
            }
        }
    }
    let mut x = String::new();
    let _ = writeln!(
        x,
        "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n<Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        pts.len(),
        types.len()
    );
    x.push_str(
        "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n",
    );
    for p in &pts {
        let _ = writeln!(x, "{:e} {:e} {:e}", p[0], p[1], p[2]);
    }
    x.push_str("</DataArray>\n</Points>\n<Cells>\n");
    let list = |name: &str, ty: &str, v: &mut dyn Iterator<Item = String>| {
        let mut s = format!("<DataArray type=\"{ty}\" Name=\"{name}\" format=\"ascii\">\n");
        for (k, e) in v.enumerate() {
            s.push_str(&e);
            s.push(if k % 16 == 15 { '\n' } else { ' ' });
        }
        s.push_str("\n</DataArray>\n");
        s
    };
    x.push_str(&list(
        "connectivity",
        "Int64",
        &mut conn.iter().map(|c| c.to_string()),
    ));
    x.push_str(&list(
        "offsets",
        "Int64",
        &mut offsets.iter().map(|c| c.to_string()),
    ));
    x.push_str(&list(
        "types",
        "UInt8",
        &mut types.iter().map(|c| c.to_string()),
    ));
    x.push_str("</Cells>\n<CellData>\n");
    for (k, name) in ["device", "part", "hole", "injector"].iter().enumerate() {
        x.push_str(&list(
            name,
            "Int32",
            &mut fields[k].iter().map(|c| c.to_string()),
        ));
    }
    x.push_str("</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n");
    let dir = out.join("spray");
    std::fs::create_dir_all(&dir)?;
    let path = dir.join("devices.vtu");
    std::fs::write(&path, x)?;
    Ok(Some(path))
}

/// The sprays of a run, or `None` without `[spray]`.
pub fn create(
    case: &FlowCase,
    mesh: &Mesh,
    geo: &Geometry,
    loc: &foehncraft_mesh::locate::Locator,
) -> Result<Option<foehncraft_particles::Spray>> {
    if !parcels(case) {
        return Ok(None);
    }
    if case.spray.evaporation.on() {
        check_evaporation(case)?;
    }
    let env = foehncraft_particles::Env { mesh, geo, loc };
    let mut sp =
        foehncraft_particles::Spray::new(&case.spray, &env, rules(case, mesh), gravity(case))
            .map_err(|e| err(diag::SPRAY_CONFIG, "spray", format!("{e:#}")))?;
    // a two-dimensional case lies in the x-y plane: eddies without z
    sp.set_planar(crate::case::dimension(case) == 2);
    // the vapour of an evaporating liquid (SP4): its species data
    if let Some(v) = case.spray.liquid.vapour.as_ref()
        && case.spray.evaporation.on()
    {
        let rec = crate::species::database().get(v).ok_or_else(|| {
            err(
                diag::SPRAY_CONFIG,
                "spray.liquid.vapour",
                format!("[spray.liquid] vapour = \"{v}\" is not a species of the data file"),
            )
        })?;
        sp.set_vapour(Some(foehncraft_particles::Vapour {
            species: rec.kernel(),
        }));
        sp.set_carrier(carrier(case, v)?);
    }
    // the Peng-Robinson surface at the run's p₀ (D311): the operating
    // pressure, as `GasVapour` gives it (a closed volume is refused above)
    if let Some(link) = VapourLink::of(case) {
        sp.set_surface_pressure(link.p_op).map_err(|e| {
            err(
                diag::SPRAY_CONFIG,
                "spray.evaporation.peng_robinson",
                format!("{e:#}"),
            )
        })?;
    }
    sp.fill(&env, 0.0)
        .map_err(|e| err(diag::SPRAY_CONFIG, "spray.fill", format!("{e:#}")))?;
    Ok(Some(sp))
}

/// Gives the gas of the start state the room the parcels leave it (a bed of
/// `[[spray.fill]]`), before the first step, so that the bed does not push
/// its volume of gas out at once.
pub fn start_room(
    fl: &mut crate::simplec::Flow,
    sp: &foehncraft_particles::Spray,
    env: &foehncraft_particles::Env,
) -> Result<()> {
    if !sp.config().displaces_gas() || sp.parcels.is_empty() {
        return Ok(());
    }
    let volume = sp.liquid_volume_now(env)?;
    if let Some(d) = fl.density.as_deref_mut() {
        let most = sp.config().max_displaced();
        let (e, _) = gas_fraction(&volume, &env.geo.cell_volume, d.rho.len(), most);
        d.set_gas_fraction(Some(e));
        fl.refresh_density()?;
    }
    Ok(())
}

/// The state for a restart file.
pub fn state(spray: Option<&foehncraft_particles::Spray>) -> Result<Option<Vec<u8>>> {
    spray.map(|s| s.state()).transpose()
}

/// One row of `spray.csv`; with two-way coupling the passes, the
/// coupling lag and the health numbers of the step (D254) close the row.
pub fn csv_row(
    step: usize,
    sp: &foehncraft_particles::Spray,
    zone: &[u32],
    c: Option<&StepCoupling>,
) -> String {
    let t = &sp.tally;
    let com = sp.centre_of_mass();
    let d32 = sp
        .moments(None, zone)
        .stats(&foehncraft_particles::HistSpec::default())
        .d32;
    let t_mean = match sp.mass_in_flow() {
        // (sugar and film have their own specific heats: the mean by mass)
        m if m > 0.0 && sp.is_wet() => sp.mean_temperature(),
        m if m > 0.0 => sp.enthalpy() / (m * sp.config().liquid.specific_heat),
        _ => f64::NAN,
    };
    let mut extra = format!(",{:e},{:e},{:e},{d32:e},{t_mean:e}", com[0], com[1], com[2]);
    for i in sp.injector_stats() {
        extra.push_str(&format!(
            ",{},{:e},{:e},{:e}",
            i.parcels, i.mass, i.penetration, i.farthest
        ));
        if sp.config().ecn.is_some() {
            for l in &i.liquid_length {
                extra.push_str(&format!(",{l:e}"));
            }
            if sp.evaporates() {
                extra.push_str(&format!(",{:e}", i.vapour_penetration.unwrap_or(0.0)));
            }
        }
    }
    if let Some(c) = c {
        extra.push_str(&format!(
            ",{},{:e},{},{:e},{:e},{:e},{:e},{:e},{:e},{:e},{},{:e},{:e}",
            c.passes,
            c.lag,
            u8::from(c.unconverged),
            c.gas_momentum[0],
            c.gas_momentum[1],
            c.gas_momentum[2],
            c.gas_power,
            c.coupling_max,
            c.coupling_share,
            c.liquid_fraction_max,
            c.parcels_per_cell_max,
            c.gas_heat,
            c.coupling_heat_max
        ));
    }
    if sp.evaporates() {
        extra.push_str(&format!(
            ",{:e},{}",
            sp.tally.evaporated_mass, sp.tally.evaporated_parcels
        ));
        if sp.config().coupling.two_way() {
            let z = StepCoupling::default();
            let c = c.unwrap_or(&z);
            extra.push_str(&format!(
                ",{:e},{:e},{:e},{},{:e}",
                c.gas_vapour,
                c.gas_mass - c.gas_vapour,
                c.coupling_vapour_max,
                c.limiter_cells,
                c.limiter_mass
            ));
        }
    }
    if sp.config().breakup.on() {
        extra.push_str(&format!(",{},{}", t.child_parcels, t.rt_breakups));
        if sp.config().breakup.act() {
            extra.push_str(&format!(",{}", t.act_children));
        }
    }
    if turbulence_work(sp) {
        extra.push_str(&format!(",{:e}", c.map_or(0.0, |c| c.gas_turbulence)));
    }
    if sp.config().collision.on() {
        extra.push_str(&format!(
            ",{},{},{:e},{},{}",
            t.collisions,
            t.coalescences,
            t.drop_collisions,
            t.merged_parcels,
            t.collision_capped_cells
        ));
    }
    if sp.config().displaces_gas() {
        let (a, n) = c.map_or((0.0, 0), |c| (c.liquid_share_max, c.liquid_capped_cells));
        extra.push_str(&format!(",{a:e},{n}"));
    }
    if sp.config().dense.is_some() {
        let d = c.map(|c| c.books.dense).unwrap_or_default();
        extra.push_str(&format!(
            ",{:e},{:e},{:e},{},{}",
            d.solids_max, d.stress_max, d.collision_loss, d.newton, d.cg
        ));
    }
    format!(
        "{step},{:e},{},{:e},{:e},{:e},{:e},{:e},{},{},{}{extra}",
        sp.time,
        sp.parcels.len(),
        t.injected_mass,
        sp.mass_in_flow(),
        t.deposited_mass.iter().sum::<f64>(),
        t.escaped_mass.iter().sum::<f64>(),
        t.lost_mass,
        t.lost_parcels,
        t.rebounds,
        t.substeps
    )
}

/// Ends the pass `begun` of the step ([`foehncraft_particles::Spray::pass_begin`])
/// and commits it, books the row of `spray.csv` and writes the parcel file
/// when it is due. `tracked` is the result of the tracking kernel on the
/// device (`device_pass`); the parcels it does not hold or gave back
/// move in the gas of the solution `sol`, which may be left out when there
/// are none (GPU plan G8). Returns the parcels lost in this step and
/// the parcel file written.
#[allow(clippy::too_many_arguments)]
pub fn step(
    case: &FlowCase,
    sp: &mut foehncraft_particles::Spray,
    begun: foehncraft_particles::spray::Begun,
    tracked: Option<&foehncraft_particles::spray::Tracks>,
    sol: Option<&Solution>,
    mesh: &Mesh,
    geo: &Geometry,
    loc: &foehncraft_mesh::locate::Locator,
    n: usize,
    out: &std::path::Path,
    name: &str,
    csv: &mut crate::monitor::History,
    heat: Option<&GasHeat>,
    vapour: Option<&GasVapour>,
    seconds: &mut crate::simplec::SprayTimings,
) -> Result<(u64, Option<std::path::PathBuf>)> {
    let env = foehncraft_particles::Env { mesh, geo, loc };
    let lost0 = sp.tally.lost_parcels;
    let gas = sol.map(|sol| FlowGas {
        fields: GasFields::of(sol),
        geo,
        heat,
        vapour,
    });
    // (as `Spray::advance`: the pass, then its commit)
    let clock = std::time::Instant::now();
    let pass = sp.pass_end(
        &env,
        begun,
        tracked,
        gas.as_ref().map(|g| g as &dyn foehncraft_particles::Gas),
    )?;
    seconds.parcels += clock.elapsed().as_secs_f64();
    let (kernel, all) = pass.kernel_parcels();
    seconds.kernel_tracks += kernel;
    seconds.device_tracks += tracked.map_or(0, |t| t.done() as u64);
    seconds.tracks += all;
    let clock = std::time::Instant::now();
    sp.commit(&env, pass, None);
    if let Some(v) = vapour {
        sp.set_vapour_penetration(&v.y, &geo.cell_centroid);
    }
    csv.row(&csv_row(n, sp, &mesh.cell_zone, None));
    let every = case.spray.write_every;
    let mut file = None;
    if every > 0 && n.is_multiple_of(every) {
        file = write_parcels(sp, out, name, n)?;
    }
    seconds.closing += clock.elapsed().as_secs_f64();
    Ok((sp.tally.lost_parcels - lost0, file))
}

/// As [`step`] for a two-way step: the closing step of the passes `done`
/// (D250) instead of a one-way advance. Returns the parcels lost, the
/// parcel file written and the coupling of the step.
#[allow(clippy::too_many_arguments)]
pub fn step_coupled(
    case: &FlowCase,
    sp: &mut foehncraft_particles::Spray,
    fl: &mut crate::simplec::Flow,
    done: Passes,
    mesh: &Mesh,
    geo: &Geometry,
    loc: &foehncraft_mesh::locate::Locator,
    n: usize,
    out: &std::path::Path,
    name: &str,
    csv: &mut crate::monitor::History,
) -> Result<(u64, Option<std::path::PathBuf>, StepCoupling)> {
    let env = foehncraft_particles::Env { mesh, geo, loc };
    let lost0 = sp.tally.lost_parcels;
    let c = close(sp, &env, fl, done)?;
    if sp.config().ecn.is_some()
        && let Some(link) = VapourLink::of(case)
        && let Some(sc) = fl.scalars.as_ref()
        && let Some(y) = sc.field_values(fl.dev.as_mut(), &link.field)?
    {
        sp.set_vapour_penetration(&y, &geo.cell_centroid);
    }
    csv.row(&csv_row(n, sp, &mesh.cell_zone, Some(&c)));
    let every = case.spray.write_every;
    let mut file = None;
    if every > 0 && n.is_multiple_of(every) {
        file = write_parcels(sp, out, name, n)?;
    }
    Ok((sp.tally.lost_parcels - lost0, file, c))
}

/// The coupling over a run (D252, D254): health numbers in `result.json`.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct CouplingSummary {
    /// Coupled steps.
    pub steps: u64,
    /// Parcel passes over the run.
    pub passes: u64,
    /// Steps that ended at max_passes with the lag above the tolerance.
    pub unconverged_steps: u64,
    /// Largest coupling lag at the end of a step.
    pub lag_max: f64,
    /// Largest Δt/τ of the gas momentum of a spray cell.
    pub coupling_max: f64,
    /// Largest liquid volume fraction of a cell.
    pub liquid_fraction_max: f64,
    /// Most parcels in one cell.
    pub parcels_per_cell_max: u32,
    /// Momentum the gas received over the run (kg m/s).
    pub gas_impulse: [f64; 3],
    /// Heat the gas received over the run (J, SP2b).
    pub gas_heat: f64,
    /// Largest Δt/τ of the gas temperature of a spray cell.
    pub coupling_heat_max: f64,
    /// Vapour the gas received over the run (kg, SP5).
    #[serde(skip_serializing_if = "is_zero")]
    pub gas_vapour: f64,
    /// Steps in which the saturation limiter acted (D253).
    #[serde(skip_serializing_if = "is_zero_u64")]
    pub limiter_steps: u64,
    /// The vapour it held back over the run (kg).
    #[serde(skip_serializing_if = "is_zero")]
    pub limiter_mass: f64,
    /// Work of the parcels' eddies on the turbulence of the gas over the
    /// run (J; D330): negative, what the drops took out of k.
    #[serde(skip_serializing_if = "is_zero")]
    pub gas_turbulence_work: f64,
    /// Largest liquid volume fraction the gas equations took (D316).
    #[serde(skip_serializing_if = "is_zero")]
    pub liquid_share_max: f64,
    /// Most cells of a step held at `max_liquid_fraction` (D316).
    #[serde(skip_serializing_if = "is_zero_u32")]
    pub liquid_capped_cells: u32,
}

fn is_zero_u32(x: &u32) -> bool {
    *x == 0
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_zero_u64(x: &u64) -> bool {
    *x == 0
}

impl CouplingSummary {
    /// Adds a step of size `dt`.
    pub fn add(&mut self, c: &StepCoupling, dt: f64) {
        self.steps += 1;
        self.passes += u64::from(c.passes);
        self.unconverged_steps += u64::from(c.unconverged);
        self.lag_max = self.lag_max.max(c.lag);
        self.coupling_max = self.coupling_max.max(c.coupling_max);
        self.liquid_fraction_max = self.liquid_fraction_max.max(c.liquid_fraction_max);
        self.parcels_per_cell_max = self.parcels_per_cell_max.max(c.parcels_per_cell_max);
        for k in 0..3 {
            self.gas_impulse[k] += dt * c.gas_momentum[k];
        }
        self.gas_heat += dt * c.gas_heat;
        self.coupling_heat_max = self.coupling_heat_max.max(c.coupling_heat_max);
        self.gas_vapour += dt * c.gas_vapour;
        if c.limiter_cells > 0 {
            self.limiter_steps += 1;
            self.limiter_mass += dt * c.limiter_mass;
        }
        self.gas_turbulence_work += dt * c.gas_turbulence;
        self.liquid_share_max = self.liquid_share_max.max(c.liquid_share_max);
        self.liquid_capped_cells = self.liquid_capped_cells.max(c.liquid_capped_cells);
    }
}

/// Writes `spray/parcels_<step>.vtkhdf`; returns its path (`None` in a
/// build without HDF5).
pub fn write_parcels(
    sp: &foehncraft_particles::Spray,
    out: &std::path::Path,
    name: &str,
    n: usize,
) -> Result<Option<std::path::PathBuf>> {
    #[cfg(feature = "hdf5")]
    {
        let dir = out.join("spray");
        std::fs::create_dir_all(&dir)?;
        let path = dir.join(format!("parcels_{n:06}.vtkhdf"));
        sp.write(&path, name, n as u64)?;
        Ok(Some(path))
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = (sp, out, name, n);
        Ok(None)
    }
}

/// The mass book at the end of the run: released (injected and handed over
/// by the fog) = in the flow + stuck + left + lost + evaporated, to
/// round-off (SPR005).
pub fn finish(sp: &foehncraft_particles::Spray) -> Result<()> {
    let t = &sp.tally;
    let total = sp.mass_in_flow()
        + t.deposited_mass.iter().sum::<f64>()
        + t.escaped_mass.iter().sum::<f64>()
        + t.lost_mass
        + t.evaporated_mass;
    // released: injected, and handed over by the fog (C3, D400)
    let released = t.injected_mass + t.fog_mass;
    if (released - total).abs() > 1e-9 * released.max(1e-300) {
        return Err(err(
            diag::SPRAY_BOOK,
            "spray",
            format!(
                "the spray mass book does not close: released {released:e} kg (of it {:e} kg \
                 from the fog), accounted for {total:e} kg",
                t.fog_mass
            ),
        ));
    }
    Ok(())
}

/// The statistics of a parcel file (the tools `post.droplets` and
/// `post.penetration`, D267): the same sums as the run.
#[derive(Debug, Clone, serde::Serialize)]
pub struct FileStatistics {
    /// The parcel file.
    pub file: std::path::PathBuf,
    /// Time of the file (s).
    pub time: Option<f64>,
    /// Step of the file.
    pub step: Option<u64>,
    /// Droplet statistics of all parcels of the file (or of those in the
    /// volume datum asked for).
    pub statistics: foehncraft_particles::Stats,
    /// The histogram: lower bin edges (m), droplets and mass (kg) per bin.
    pub histogram: Histogram,
    /// Per injector of the case: parcels, liquid, penetration.
    pub injectors: Vec<foehncraft_particles::InjectorStats>,
    /// How the numbers are defined.
    pub definitions: &'static str,
}

/// A droplet size histogram.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Histogram {
    /// Bin edges (m), bins + 1.
    pub edges: Vec<f64>,
    /// Droplets per bin.
    pub droplets: Vec<f64>,
    /// Mass per bin (kg).
    pub mass: Vec<f64>,
    /// Droplets and mass below the first edge.
    pub under: [f64; 2],
    /// Droplets and mass above the last edge.
    pub over: [f64; 2],
}

/// The statistics of the parcel file `file` of a run of `case` (its
/// liquid, injectors and penetration settings), with the bins `spec`;
/// with `datum` only the parcels inside that volume datum of the case.
/// A field the file lacks is reported with the fields it has.
#[cfg(feature = "hdf5")]
pub fn file_statistics(
    case: &FlowCase,
    file: &std::path::Path,
    spec: foehncraft_particles::HistSpec,
    datum: Option<&str>,
) -> Result<FileStatistics> {
    let pf = foehncraft_mesh::vtkhdf::read_points(file)?;
    let field = |name: &str, comps: usize| -> Result<&Vec<f64>> {
        match pf.fields.get(name) {
            Some((v, c)) if *c == comps => Ok(v),
            _ => {
                let have: Vec<String> = pf
                    .fields
                    .iter()
                    .map(|(k, (_, c))| format!("{k} ({c})"))
                    .collect();
                Err(err(
                    diag::SPRAY_CONFIG,
                    "spray",
                    format!(
                        "{}: no point field `{name}` with {comps} component(s); the file has {}",
                        file.display(),
                        have.join(", ")
                    ),
                ))
            }
        }
    };
    let d = field("diameter", 1)?;
    let count = field("droplets", 1)?;
    let vel = field("velocity", 3)?;
    let id: Vec<u64> = field("parcel_id", 1)?.iter().map(|&x| x as u64).collect();
    let v: Vec<[f64; 3]> = vel.as_chunks::<3>().0.to_vec();
    let rho = pf
        .numbers
        .get("liquid_density")
        .copied()
        .unwrap_or(case.spray.liquid.density);
    let mut keep: Vec<bool> = vec![true; id.len()];
    if let Some(name) = datum {
        let names: Vec<&str> = case
            .datums
            .iter()
            .filter(|x| matches!(x.kind.as_str(), "box" | "cylinder"))
            .map(|x| x.name.as_str())
            .collect();
        let sec = case
            .datums
            .iter()
            .find(|x| x.name == name && matches!(x.kind.as_str(), "box" | "cylinder"))
            .ok_or_else(|| {
                err(
                    diag::DATUM_CONFIG,
                    "datum",
                    format!(
                        "the case has no box or cylinder datum `{name}`; it has {}",
                        if names.is_empty() {
                            "none".into()
                        } else {
                            names.join(", ")
                        }
                    ),
                )
            })?;
        let vol = match sec.kind.as_str() {
            "box" => foehncraft_particles::Volume::Box {
                lower: sec.lower.unwrap_or_default(),
                upper: sec.upper.unwrap_or_default(),
            },
            _ => foehncraft_particles::Volume::Cylinder {
                start: sec.start.unwrap_or_default(),
                end: sec.end.unwrap_or_default(),
                radius: sec.radius.unwrap_or_default(),
            },
        };
        for (i, k) in keep.iter_mut().enumerate() {
            *k = vol.contains(pf.points[i], 0, &[]);
        }
    }
    let pick =
        |a: &[f64]| -> Vec<f64> { a.iter().zip(&keep).filter(|x| *x.1).map(|x| *x.0).collect() };
    let ids: Vec<u64> = id
        .iter()
        .zip(&keep)
        .filter(|x| *x.1)
        .map(|x| *x.0)
        .collect();
    let vs: Vec<[f64; 3]> = v.iter().zip(&keep).filter(|x| *x.1).map(|x| *x.0).collect();
    let xs: Vec<[f64; 3]> = pf
        .points
        .iter()
        .zip(&keep)
        .filter(|x| *x.1)
        .map(|x| *x.0)
        .collect();
    // the mirror planes of the ECN projection the run wrote (D315)
    let mirrors = match pf.text.get("ecn_mirrors") {
        Some(t) => foehncraft_particles::spray::parse_mirrors(t).map_err(|e| {
            err(
                diag::SPRAY_CONFIG,
                "ecn_mirrors",
                format!("{}: {e:#}", file.display()),
            )
        })?,
        None => Vec::new(),
    };
    let (ds, cs) = (pick(d), pick(count));
    let m = foehncraft_particles::moments_of(&spec, &ids, &ds, &cs, &vs, rho);
    let masses: Vec<f64> = ds
        .iter()
        .zip(&cs)
        .map(|(d, c)| c * rho * std::f64::consts::PI / 6.0 * d * d * d)
        .collect();
    Ok(FileStatistics {
        file: file.to_path_buf(),
        time: pf.numbers.get("time").copied(),
        step: pf.numbers.get("step").map(|&s| s as u64),
        statistics: m.stats(&spec),
        histogram: Histogram {
            edges: spec.edges(),
            droplets: m.hist_n.clone(),
            mass: m.hist_m.clone(),
            under: m.under,
            over: m.over,
        },
        injectors: foehncraft_particles::injector_stats_mirrored(
            &case.spray,
            &ids,
            &xs,
            &masses,
            None,
            &mirrors,
        ),
        definitions: DEFINITIONS,
    })
}

/// Without HDF5 there are no parcel files to read.
#[cfg(not(feature = "hdf5"))]
pub fn file_statistics(
    _case: &FlowCase,
    _file: &std::path::Path,
    _spec: foehncraft_particles::HistSpec,
    _datum: Option<&str>,
) -> Result<FileStatistics> {
    anyhow::bail!("parcel files are VTKHDF: this build has no HDF5 (feature `hdf5`)")
}

/// The bins of a droplet size histogram.
pub use foehncraft_particles::HistSpec;

// ---------------------------------------------------------------------------
// Two-way coupling (SP2, D247 to D252)

/// The momentum sources of a spray in value-plus-slope form (D250), per
/// spray cell: S = E − β (u − u*), with E the exchange of the pass (N), β
/// the summed slope (kg/s) and u* the frozen cell velocity of the pass.
#[derive(Debug, Clone, Default)]
pub struct MomentumSource {
    /// Cells, ascending.
    pub cells: Vec<u32>,
    /// E per cell (N).
    pub e: Vec<[f64; 3]>,
    /// β per cell (kg/s).
    pub beta: Vec<f64>,
    /// u* per cell (m/s).
    pub ustar: Vec<[f64; 3]>,
}

impl MomentumSource {
    /// The sources of the per-cell sums `src` of a pass over a step `dt`,
    /// frozen at the cell velocities `u`.
    pub fn of(
        src: &foehncraft_particles::CellSources,
        dt: f64,
        u: &dyn Fn(usize) -> [f64; 3],
    ) -> Self {
        Self::with(src, dt, src.cells.iter().map(|&c| u(c as usize)).collect())
    }

    /// As [`MomentumSource::of`] with the velocities `ustar` of the cells
    /// of `src`, in their order.
    pub fn with(src: &foehncraft_particles::CellSources, dt: f64, ustar: Vec<[f64; 3]>) -> Self {
        Self {
            cells: src.cells.clone(),
            e: src
                .impulse
                .iter()
                .map(|i| [i[0] / dt, i[1] / dt, i[2] / dt])
                .collect(),
            beta: src.slope.iter().map(|b| b / dt).collect(),
            ustar,
        }
    }
}

impl crate::simplec::Flow {
    /// Adds the momentum sources of a two-way coupled spray to the rows
    /// just assembled (relaxation `alpha`), as the porous sink does: β on
    /// the diagonal of each component (Patankar 1980), E + β u* on the
    /// right-hand side, and β to D, D^s and D^C of the pressure correction.
    ///
    /// The momentum rows of the volume sources (step 35, BFB-4a) take the
    /// same path.
    pub(crate) fn add_spray_momentum(&mut self, alpha: f64, theta: f64) -> Result<()> {
        // (the volume sources marked: their explicit rows leave D alone)
        let srcs: Vec<(&MomentumSource, bool)> = [
            (self.spray_momentum.as_ref(), false),
            (self.volume_momentum.as_ref(), true),
        ]
        .into_iter()
        .filter_map(|(s, v)| s.filter(|s| !s.cells.is_empty()).map(|s| (s, v)))
        .collect();
        if srcs.is_empty() {
            return Ok(());
        }
        // the rows of the source cells alone (GPU plan G8): their values
        // come from the device, take the sources in the order of before and
        // go back; every other row stays where it is
        let mut cells: Vec<u32> = srcs
            .iter()
            .flat_map(|(s, _)| s.cells.iter().copied())
            .collect();
        cells.sort_unstable();
        cells.dedup();
        let (f, w) = (self.f, self.w);
        let bufs: Vec<Buf> =
            f.u.all()
                .into_iter()
                .chain(w.diag.all())
                .chain(w.rhs.all())
                .chain([w.d, w.ds, w.dc])
                .collect();
        let mut at = self.dev.gather_many(&bufs, &cells)?;
        let vol = &self.disc.cell_volume;
        {
            let (u, rest) = at.split_at_mut(3);
            let (diag, rest) = rest.split_at_mut(3);
            let (rhs, rest) = rest.split_at_mut(3);
            let [d, ds, dc] = rest else {
                anyhow::bail!("spray momentum: twelve fields");
            };
            for (src, volume) in srcs {
                for (j, &c) in src.cells.iter().enumerate() {
                    // (the position of the cell among the gathered rows)
                    let Ok(k) = cells.binary_search(&c) else {
                        continue;
                    };
                    let c = c as usize;
                    let b = src.beta[j];
                    if volume && b == 0.0 {
                        // an explicit force alone (D, D^s, D^C unchanged)
                        for (r, e) in rhs.iter_mut().zip(src.e[j]) {
                            r[k] += e;
                        }
                        continue;
                    }
                    for i in 0..3 {
                        diag[i][k] += b / alpha;
                        rhs[i][k] += src.e[j][i] + b * src.ustar[j][i] + (b / alpha - b) * u[i][k];
                    }
                    let add = b / (alpha * vol[c]);
                    d[k] = 1.0 / (1.0 / d[k] + add);
                    dc[k] = 1.0 / (1.0 / dc[k] + add);
                    ds[k] = 1.0 / (1.0 / ds[k] + add / theta);
                }
            }
        }
        // (the velocities are read only)
        self.dev.scatter_many(&bufs[3..], &cells, &at[3..])
    }
}

/// The parcel passes of one time step of a two-way coupled spray (D252):
/// a pass from the old level in every outer iteration until the coupling
/// lag is below the tolerance or the largest number of passes is reached.
pub struct TwoWay<'a> {
    sp: &'a foehncraft_particles::Spray,
    env: foehncraft_particles::Env<'a>,
    geo: &'a Geometry,
    t0: f64,
    dt: f64,
    limit: u32,
    converged: bool,
    tolerance: f64,
    /// Passes run so far in this step.
    pub passes: u32,
    /// The coupling lag after each pass.
    pub lags: Vec<f64>,
    /// The last pass and its frozen cell velocities and temperatures.
    pass: Option<Frozen>,
    /// The cell velocities of the start of the step (by cell).
    u_old: Vec<(u32, [f64; 3])>,
    /// The cell temperatures of the start of the step (by cell; SP2b).
    t_old: Vec<(u32, f64)>,
    /// The vapour of an evaporating spray (SP5).
    vapour: Option<VapourLink>,
    /// The vapour mass fractions of the start of the step (by cell).
    y_old: Vec<(u32, f64)>,
    /// The saturation limiter on the last pass (D253): cells, mass held
    /// back per second.
    limited: (u32, f64),
    /// Cells whose liquid volume fraction the gas equations took at
    /// `max_liquid_fraction` in the last pass (D316).
    capped: u32,
}

/// A pass with the frozen gas state of its cells.
pub struct Frozen {
    /// The pass.
    pub pass: foehncraft_particles::Pass,
    /// u* per cell of the sources.
    pub ustar: Vec<[f64; 3]>,
    /// T* per cell of the sources (empty without an energy equation).
    pub tstar: Vec<f64>,
    /// Y* of the vapour per cell of the sources (empty without
    /// evaporation, SP5).
    pub ystar: Vec<f64>,
}

impl<'a> TwoWay<'a> {
    /// The passes of the step from `t0` of size `dt`.
    pub fn new(
        sp: &'a foehncraft_particles::Spray,
        env: foehncraft_particles::Env<'a>,
        geo: &'a Geometry,
        t0: f64,
        dt: f64,
        vapour: Option<VapourLink>,
    ) -> Self {
        let c = sp.config().coupling;
        let (limit, converged) = c.pass_limit();
        Self {
            sp,
            env,
            geo,
            t0,
            dt,
            limit,
            converged,
            tolerance: c.tolerance,
            passes: 0,
            lags: Vec::new(),
            pass: None,
            u_old: Vec::new(),
            t_old: Vec::new(),
            vapour: vapour.filter(|_| sp.evaporates()),
            y_old: Vec::new(),
            limited: (0, 0.0),
            capped: 0,
        }
    }

    /// The passes of the step, for [`close`].
    pub fn finish(mut self) -> Passes {
        Passes {
            passes: self.passes,
            lag: self.lag(),
            unconverged: self.unconverged(),
            last: self.pass.take(),
            limited: self.limited,
            capped: self.capped,
        }
    }

    /// The last coupling lag (0 before a pass).
    pub fn lag(&self) -> f64 {
        self.lags.last().copied().unwrap_or(0.0)
    }

    /// Whether the step ended at the largest number of passes with the lag
    /// above the tolerance (a health number, D252).
    pub fn unconverged(&self) -> bool {
        self.converged && self.lag() > self.tolerance
    }
}

/// The passes of one step ([`TwoWay::finish`]).
pub struct Passes {
    /// Passes run.
    pub passes: u32,
    /// Coupling lag of the last.
    pub lag: f64,
    /// Ended at the largest number with the lag above the tolerance.
    pub unconverged: bool,
    /// The last pass and its frozen gas state.
    pub last: Option<Frozen>,
    /// The saturation limiter on the last pass (D253): cells, kg/s.
    pub limited: (u32, f64),
    /// Cells at `max_liquid_fraction` in the last pass (D316).
    pub capped: u32,
}

/// The coupling lag of D252: the largest change of the gas velocity of a
/// spray cell against the frozen state of the pass, over a velocity scale
/// of the step: the larger of the largest slip velocity of the spray cells
/// (|impulse| / slope of a cell) and the largest change of the gas velocity
/// of a spray cell over the step (against `u_old`, the state the step
/// started from). Both are velocity differences, so the measure does not
/// depend on the frame; the second keeps it finite where the parcels have
/// come to rest in the gas. The first pass of a step has a lag of 1 or
/// less by construction.
pub fn coupling_lag(
    src: &foehncraft_particles::CellSources,
    ustar: &[[f64; 3]],
    u_old: &[[f64; 3]],
    u: &[[f64; 3]],
) -> f64 {
    let norm = |a: [f64; 3], b: [f64; 3]| {
        let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    };
    let (mut du, mut scale, mut umax) = (0.0f64, 0.0f64, 0.0f64);
    for (j, &un) in u.iter().enumerate().take(src.cells.len()) {
        du = du.max(norm(un, ustar[j]));
        scale = scale.max(norm(un, u_old[j]));
        let i = src.impulse[j];
        if src.slope[j] > 0.0 {
            scale = scale.max(norm(i, [0.0; 3]) / src.slope[j]);
        }
        umax = umax.max(norm(un, [0.0; 3]));
    }
    du / scale.max(1e-12 * (1.0 + umax))
}

/// The coupling lag of the temperature (SP2b), as [`coupling_lag`]: the
/// largest change of the gas temperature of a spray cell against the
/// frozen state of the pass, over the larger of the largest temperature
/// difference of parcels and gas (|heat| / heat slope of a cell) and the
/// largest change of the gas temperature of a spray cell over the step.
pub fn coupling_lag_heat(
    src: &foehncraft_particles::CellSources,
    tstar: &[f64],
    t_old: &[f64],
    t: &[f64],
) -> f64 {
    let (mut dt, mut scale, mut tmax) = (0.0f64, 0.0f64, 0.0f64);
    for (j, &tn) in t.iter().enumerate().take(src.cells.len()) {
        dt = dt.max((tn - tstar[j]).abs());
        scale = scale.max((tn - t_old[j]).abs());
        if src.heat_slope[j] > 0.0 {
            scale = scale.max(src.heat[j].abs() / src.heat_slope[j]);
        }
        tmax = tmax.max(tn.abs());
    }
    dt / scale.max(1e-12 * (1.0 + tmax))
}

/// The coupling lag of the vapour (SP5), as [`coupling_lag_heat`]: the
/// largest change of the vapour mass fraction of a spray cell against the
/// frozen state of the pass, over the larger of the largest gap to the
/// saturation (|vapour| / vapour slope of a cell) and the largest change of
/// the vapour mass fraction of a spray cell over the step.
pub fn coupling_lag_vapour(
    src: &foehncraft_particles::CellSources,
    ystar: &[f64],
    y_old: &[f64],
    y: &[f64],
) -> f64 {
    let (mut dy, mut scale) = (0.0f64, 0.0f64);
    for (j, &yn) in y.iter().enumerate().take(src.cells.len()) {
        dy = dy.max((yn - ystar[j]).abs());
        scale = scale.max((yn - y_old[j]).abs());
        if src.vapour_slope[j] > 0.0 {
            scale = scale.max(src.vapour[j].abs() / src.vapour_slope[j]);
        }
    }
    dy / scale.max(1e-12)
}

/// The vapour of a spray cell at the vapour mass fraction `y` (kg/s, SP5,
/// D250): S_v = (E − β (Y − Y*)) / Δt.
fn vapour_source(
    src: &foehncraft_particles::CellSources,
    j: usize,
    ystar: f64,
    y: f64,
    dt: f64,
) -> f64 {
    (src.vapour[j] - src.vapour_slope[j] * (y - ystar)) / dt
}

/// The gas that flows into each cell (D253): per cell the mass flow in
/// through its faces (kg/s) and the flow-weighted vapour mass fraction and
/// temperature of what comes in (the upwind cell of an interior face; the
/// cell's own state for a boundary face, which keeps the capacity on the
/// small side next to an inlet).
pub struct Inflow {
    m: Vec<f64>,
    y: Vec<f64>,
    t: Vec<f64>,
}

impl Inflow {
    /// The inflow of every cell of the mesh of `d` by the face mass fluxes
    /// `mass_flux`, with the gas states of `gas`.
    pub fn of(
        d: &foehncraft_fv::disc::Discretisation,
        mass_flux: &[f64],
        gas: &dyn Gas,
        geo: &Geometry,
    ) -> Self {
        let n = d.n_cells;
        let state = |c: usize| {
            let g = gas.at(c, geo.cell_centroid[c]);
            (g.y_v, g.t)
        };
        let (mut m, mut y, mut t) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut add = |c: usize, q: f64, (yv, tv): (f64, f64)| {
            m[c] += q;
            y[c] += q * yv;
            t[c] += q * tv;
        };
        for (f, &q) in mass_flux.iter().enumerate().take(d.n_faces) {
            let o = d.owner[f] as usize;
            if o >= n {
                continue;
            }
            if f < d.n_interior {
                let nb = d.neighbour[f] as usize;
                if nb >= n {
                    continue;
                }
                if q > 0.0 {
                    add(nb, q, state(o));
                } else if q < 0.0 {
                    add(o, -q, state(nb));
                }
            } else if q < 0.0 {
                add(o, -q, state(o));
            }
        }
        for c in 0..n {
            if m[c] > 0.0 {
                y[c] /= m[c];
                t[c] /= m[c];
            }
        }
        Inflow { m, y, t }
    }
}

/// The factors of the saturation limiter of D253 per spray cell of
/// `src`: the vapour that brings the gas the cell holds (`store(c)`, kg; 0
/// in the steady mode) at its state and the gas that flows in over `tau`
/// (the time step; 1 in the steady mode, kg/s) at its own state to
/// adiabatic saturation is the capacity of the cell; a cell whose net
/// vapour is above it gets the factor of its evaporating records, else 1.
pub fn limiter_factors(
    sp: &foehncraft_particles::Spray,
    src: &foehncraft_particles::CellSources,
    gas: &dyn Gas,
    geo: &Geometry,
    inflow: &Inflow,
    tau: f64,
    store: &dyn Fn(usize) -> f64,
) -> Vec<f64> {
    src.cells
        .iter()
        .enumerate()
        .map(|(j, &c)| {
            let c = c as usize;
            if src.vapour[j] <= 0.0 {
                return 1.0;
            }
            let gs = gas.at(c, geo.cell_centroid[c]);
            let mut cap = sp.saturation_capacity(&gs, store(c));
            if inflow.m[c] > 0.0 {
                let gi = foehncraft_particles::GasState {
                    y_v: inflow.y[c],
                    t: inflow.t[c],
                    ..gs
                };
                cap += sp.saturation_capacity(&gi, inflow.m[c] * tau);
            }
            foehncraft_particles::limiter_factor(src.evaporated[j], src.vapour[j], cap)
        })
        .collect()
}

impl TwoWay<'_> {
    /// The sources of an evaporating spray at the current iterate (SP5):
    /// the vapour and the dilution in the species equations, the mass in
    /// the continuity (S_c = S_v of the iterate) and the heat of the pass
    /// with the enthalpy the vapour brings, in the T-form of the energy
    /// equation: q = Q − G (T − T*) − (β h)(Y − Y*)/Δt −
    /// S_v [h_v(T*) + c_pv (T − T*)], with h_v the vapour enthalpy of the
    /// parcels' reference (the liquid at 0 K) and S_v c_pv on the diagonal
    /// where S_v > 0.
    fn vapour_rows(&mut self, fl: &mut crate::simplec::Flow) -> Result<()> {
        let (Some(link), Some(fr)) = (self.vapour.as_ref(), self.pass.as_ref()) else {
            return Ok(());
        };
        if fr.ystar.len() != fr.pass.sources.cells.len() {
            return Ok(());
        }
        let Some(sc) = fl.scalars.as_ref() else {
            return Ok(());
        };
        let Some(yb) = sc.field_phi(&link.field) else {
            return Ok(());
        };
        let phys = fl.physics();
        let vol = &self.geo.cell_volume;
        let src = &fr.pass.sources;
        // the vapour and the temperature of the spray cells alone (GPU
        // plan G8), in the order of the cells of the sources
        let bufs: Vec<Buf> = [Some(yb), sc.energy_phi()].into_iter().flatten().collect();
        let mut at = fl.dev.gather_many(&bufs, &src.cells)?;
        let t = if bufs.len() == 2 {
            at.pop().unwrap_or_default()
        } else {
            Vec::new()
        };
        let y = at.pop().unwrap_or_default();
        let dt = self.dt;
        let mut mass = Vec::with_capacity(src.cells.len());
        let mut species = Vec::with_capacity(src.cells.len());
        let mut heat = Vec::with_capacity(src.cells.len());
        for (j, &c) in src.cells.iter().enumerate() {
            let cu = c as usize;
            let (ys, beta) = (fr.ystar[j], src.vapour_slope[j] / dt);
            let sv = vapour_source(src, j, ys, y[j], dt);
            mass.push((c, sv));
            species.push((
                c,
                src.vapour[j] / dt + beta * ys,
                beta,
                sv,
                phys.rho_at(cu) * vol[cu],
            ));
            if fr.tstar.len() == src.cells.len() {
                let ts = fr.tstar[j];
                let g = src.heat_slope[j] / dt;
                let hv = self.sp.gas_vapour_enthalpy(ts);
                let cpv = self.sp.vapour_cp(ts);
                let mut a = src.heat[j] / dt + g * ts
                    - src.vapour_slope_h[j] / dt * (y[j] - ys)
                    - sv * (hv - cpv * ts);
                let mut gg = g;
                if sv > 0.0 {
                    gg += sv * cpv;
                } else {
                    a -= sv * cpv * t[j];
                }
                heat.push((c, a, gg));
            }
        }
        fl.set_spray_mass(Some(mass))?;
        if let Some(sc) = fl.scalars.as_mut() {
            sc.set_spray_species(
                fl.dev.as_mut(),
                Some(crate::scalar::SpraySpecies {
                    vapour: link.field.clone(),
                    rows: species,
                    origin: crate::scalar::VapourOrigin::Spray,
                }),
            )?;
            if !heat.is_empty() {
                sc.set_energy_spray(fl.dev.as_mut(), Some(heat))?;
            }
        }
        Ok(())
    }
}

/// The sources of k and of the second variable of the turbulence model per
/// unit mass (m²/s³; m²/s⁴ for ε, 1/s² for ω) from the work of the parcels'
/// eddies of a pass (D330, KIVA-II Eqs. 7, 8 and C-4): S_k = W / (ρ V Δt);
/// ε gets c_s (ε/k) S_k with c_s = 1.5, ω of SST the same source written
/// with ε = β* k ω, (c_s − 1)(ω/k) S_k. One value per cell of the sources,
/// in their order (zero off the spray); `None` without a turbulence model.
pub(crate) fn turbulence_sources(
    src: &foehncraft_particles::CellSources,
    gas: &GasFields,
    vol: &[f64],
    dt: f64,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let (tk, second, epsilon) = gas.turbulence?;
    let at = |a: &[f64]| -> Vec<f64> { src.cells.iter().map(|&c| a[c as usize]).collect() };
    Some(turbulence_rows(
        src,
        &at(tk),
        &at(second),
        epsilon,
        gas.phys,
        vol,
        dt,
    ))
}

/// The rows of [`turbulence_sources`] from k (`tk`) and the second
/// variable (`second`, ε when `epsilon`) at the cells of `src`, in their
/// order.
fn turbulence_rows(
    src: &foehncraft_particles::CellSources,
    tk: &[f64],
    second: &[f64],
    epsilon: bool,
    phys: &crate::simplec::Physics,
    vol: &[f64],
    dt: f64,
) -> (Vec<f64>, Vec<f64>) {
    const C_S: f64 = 1.5;
    let n = src.cells.len();
    let (mut sk, mut sw) = (vec![0.0; n], vec![0.0; n]);
    for (j, (&c, &w)) in src.cells.iter().zip(&src.turb).enumerate() {
        let c = c as usize;
        let s = w / (phys.rho_at(c) * vol[c] * dt);
        if !s.is_finite() {
            continue;
        }
        let k = tk[j].max(1e-300);
        sk[j] = s;
        sw[j] = if epsilon { C_S } else { C_S - 1.0 } * second[j].max(0.0) / k * s;
    }
    (sk, sw)
}

/// Runs the tracking kernel on the device of `fl` for the parcels of the
/// pass `begun` of `sp` (GPU plan G8): the parcels read the gas velocity
/// and its gradient where the flow keeps them, so no field of the gas
/// comes to the host. `None` when the kernel does not cover the spray,
/// the device has no such kernel or its copy of the mesh is not the mesh
/// of `env` (ranks, a mesh that moved). `vapour` is the vapour of drops
/// that evaporate ([`GasVapour::job`]).
pub(crate) fn device_pass(
    fl: &mut crate::simplec::Flow,
    sp: &foehncraft_particles::Spray,
    env: &foehncraft_particles::Env,
    heat: Option<crate::device::ParcelHeat<'_>>,
    vapour: Option<crate::device::ParcelVapour<'_>>,
    begun: &foehncraft_particles::spray::Begun,
) -> Result<Option<foehncraft_particles::spray::Tracks>> {
    // the averaged gas and the room of the liquid (D316) are the host's
    let c = &sp.config().coupling;
    if c.spreading_radius.is_some() || sp.config().displaces_gas() {
        return Ok(None);
    }
    let mut tracks = foehncraft_particles::spray::Tracks::default();
    let fm = sp.fast_mesh(env);
    let mesh = fm.mesh(env);
    // (density and viscosity: `Flow::physics` without its body forces)
    let phys = &fl.phys;
    let (rho, rho0, mu) = (phys.rho_var.clone(), phys.rho, phys.mu);
    let f = fl.f;
    // the turbulence the eddies of the dispersion are drawn from (D243)
    let turbulence = fl.turbulence.as_ref().map(|t| t.k_and_second_bufs());
    // all parcels first; then those with more sub-steps than their
    // records held or more eddies than they had numbers for, with more
    // room, until none is left
    while let Some(round) = begun.round(&tracks) {
        let job = crate::device::ParcelJob {
            mesh: &mesh,
            centroid: &env.geo.cell_centroid,
            stamp: fm.stamp(),
            u: f.u,
            grad_u: f.grad_u,
            rho: rho.as_ref().map(|r| &r.0[..]),
            rho0,
            mu,
            heat,
            turbulence,
            vapour,
            cfg: sp.track_config(),
            input: &round.input,
            shape: round.shape,
        };
        match fl.dev.track_parcels(&job)? {
            Some(out) => tracks.add(&round, out)?,
            None => break,
        }
    }
    Ok((!tracks.is_empty()).then_some(tracks))
}

fn fl_old<T: Copy>(old: &[(u32, T)], c: u32) -> Option<T> {
    old.binary_search_by_key(&c, |x| x.0).ok().map(|i| old[i].1)
}

/// Inserts the value of the cells of `cells` that `old` does not hold yet
/// (the current iterate: the cell was not reached by an earlier pass).
fn add_missing<T: Copy>(old: &mut Vec<(u32, T)>, cells: &[u32], now: &dyn Fn(u32) -> T) {
    for &c in cells {
        if let Err(k) = old.binary_search_by_key(&c, |x| x.0) {
            old.insert(k, (c, now(c)));
        }
    }
}

impl crate::transient::OuterHook for TwoWay<'_> {
    fn max_outer(&self) -> usize {
        self.limit as usize
    }

    fn before_momentum(&mut self, fl: &mut crate::simplec::Flow, _k: usize) -> Result<()> {
        if self.passes >= self.limit {
            // the sources of the last pass stay (the flow iterates on); the
            // vapour's follow the gas (SP5)
            let clock = std::time::Instant::now();
            let r = self.vapour_rows(fl);
            fl.timings.spray.sources += clock.elapsed().as_secs_f64();
            return r;
        }
        let clock = std::time::Instant::now();
        let mut heat = PassHeat::of(fl, self.sp, self.vapour.is_none())?;
        let vap = match &self.vapour {
            Some(l) => GasVapour::of(fl, l, heat.host())?,
            None => None,
        };
        let seconds_heat = clock.elapsed().as_secs_f64();
        // the parcels the tracking kernel covers run on the device of the
        // flow, where the gas is (GPU plan G8, second part)
        let clock = std::time::Instant::now();
        let begun = self.sp.pass_begin(&self.env, self.t0, self.dt)?;
        let vapour = match (&vap, &self.vapour) {
            (Some(v), Some(l)) => v.job(fl, l),
            _ => None,
        };
        // (drops that evaporate need the vapour of the gas on the device)
        let out = if vap.is_none() || vapour.is_some() {
            device_pass(fl, self.sp, &self.env, heat.job(), vapour, &begun)?
        } else {
            None
        };
        let mut seconds_parcels = clock.elapsed().as_secs_f64();
        // the parcels left go to the general tracker with the fields they
        // read, not the whole host state (first part); the face fluxes for
        // the inflow of the saturation limiter
        let clock = std::time::Instant::now();
        let pg = if out.as_ref().is_none_or(|o| o.given_back() > 0) {
            heat.fetch(fl)?;
            Some(PassGas::of(fl, vap.is_some())?)
        } else {
            None
        };
        // with vapour and every parcel tracked on the device: the
        // saturation limiter below still reads the gas of the cells and
        // the face fluxes on the host, but no velocity, gradient or
        // turbulence
        let still = if vap.is_some() && pg.is_none() {
            heat.fetch(fl)?;
            let flux = fl.f.mass_flux;
            Some((fl.dev.download(flux)?, fl.physics()))
        } else {
            None
        };
        let gas = pg.as_ref().map(|pg| FlowGas {
            fields: pg.fields(),
            geo: self.geo,
            heat: heat.host(),
            vapour: vap.as_ref(),
        });
        let seconds_gas = seconds_heat + clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let mut pass = self.sp.pass_end(
            &self.env,
            begun,
            out.as_ref(),
            gas.as_ref().map(|g| g as &dyn foehncraft_particles::Gas),
        )?;
        seconds_parcels += clock.elapsed().as_secs_f64();
        let (kernel_tracks, tracks) = pass.kernel_parcels();
        let clock = std::time::Instant::now();
        let still_gas = still.as_ref().map(|(_, phys)| StillGas {
            phys,
            heat: heat.host(),
            vapour: vap.as_ref(),
        });
        let limiter: Option<(&dyn Gas, &[f64], &crate::simplec::Physics)> =
            match (&pg, &gas, &still, &still_gas) {
                _ if vap.is_none() => None,
                (Some(pg), Some(gas), ..) => Some((gas, &pg.mass_flux, &pg.phys)),
                (_, _, Some((flux, phys)), Some(gas)) => Some((gas, flux, phys)),
                _ => None,
            };
        if let Some((gas, mass_flux, phys)) = limiter {
            // the saturation limiter (D253): the gas of a cell and what
            // flows in over the step
            let inflow = Inflow::of(&fl.disc, mass_flux, gas, self.geo);
            let vol = &self.geo.cell_volume;
            let f = limiter_factors(
                self.sp,
                &pass.sources,
                gas,
                self.geo,
                &inflow,
                self.dt,
                &|c| phys.rho_at(c) * vol[c],
            );
            let cells = pass.sources.cells.clone();
            let (n, back) = self.sp.limit_vapour(&self.env, &mut pass, &|c| {
                cells.binary_search(&c).map_or(1.0, |j| f[j])
            })?;
            self.limited = (n, back / self.dt);
        }
        // the room the liquid of this pass leaves the gas (D316)
        if self.sp.config().displaces_gas() {
            self.capped = self.make_room(fl, &pass)?;
        }
        // the frozen velocity of the spray cells: of the host copy, or
        // these cells alone from the device
        let src = match &pg {
            Some(pg) => MomentumSource::of(&pass.sources, self.dt, &|c| pg.u.get(c)),
            None => {
                let u = velocity_at(fl, &pass.sources.cells)?;
                MomentumSource::with(&pass.sources, self.dt, u)
            }
        };
        let ustar = src.ustar.clone();
        let cells = src.cells.clone();
        if self.passes == 0 {
            // the state the step starts from (D248: the first pass sees it)
            self.u_old = cells.iter().copied().zip(ustar.iter().copied()).collect();
        }
        add_missing(&mut self.u_old, &cells, &|c| {
            cells.binary_search(&c).map_or([0.0; 3], |j| ustar[j])
        });
        let turb = if self.sp.config().coupling.turbulence
            == foehncraft_particles::TurbulenceCoupling::DispersionWork
        {
            match (&pg, fl.turbulence.as_ref()) {
                (Some(pg), _) => {
                    turbulence_sources(&pass.sources, &pg.fields(), &self.geo.cell_volume, self.dt)
                }
                (None, Some(t)) => {
                    let (k, second, epsilon) = t.k_and_second_at(fl.dev.as_mut(), &cells)?;
                    Some(turbulence_rows(
                        &pass.sources,
                        &k,
                        &second,
                        epsilon,
                        &fl.phys,
                        &self.geo.cell_volume,
                        self.dt,
                    ))
                }
                (None, None) => None,
            }
        } else {
            None
        };
        drop(pg);
        fl.timings.spray.gas += seconds_gas;
        fl.timings.spray.parcels += seconds_parcels;
        fl.timings.spray.kernel_tracks += kernel_tracks;
        fl.timings.spray.device_tracks += out.as_ref().map_or(0, |o| o.done() as u64);
        fl.timings.spray.tracks += tracks;
        if let (Some((sk, sw)), Some(t)) = (turb, fl.turbulence.as_mut()) {
            t.set_added_rows(fl.dev.as_mut(), &cells, sk, sw)?;
        }
        fl.spray_momentum = Some(src);
        // the heat of the pass (SP2b): S = Q − G (T − T*), Q = heat / Δt,
        // G = heat slope / Δt
        let tstar: Vec<f64> = match heat.at(fl, &cells)? {
            Some(ts) => {
                if self.passes == 0 {
                    self.t_old = cells.iter().copied().zip(ts.iter().copied()).collect();
                }
                add_missing(&mut self.t_old, &cells, &|c| {
                    cells.binary_search(&c).map_or(0.0, |j| ts[j])
                });
                let s = &pass.sources;
                let rows: Vec<(u32, f64, f64)> = cells
                    .iter()
                    .enumerate()
                    .map(|(j, &c)| {
                        let g = s.heat_slope[j] / self.dt;
                        (c, s.heat[j] / self.dt + g * ts[j], g)
                    })
                    .collect();
                if let Some(sc) = fl.scalars.as_mut() {
                    sc.set_energy_spray(fl.dev.as_mut(), Some(rows))?;
                }
                ts
            }
            None => Vec::new(),
        };
        let ystar: Vec<f64> = match &vap {
            Some(v) => {
                let ys: Vec<f64> = cells.iter().map(|&c| v.y[c as usize]).collect();
                if self.passes == 0 {
                    self.y_old = cells.iter().copied().zip(ys.iter().copied()).collect();
                }
                add_missing(&mut self.y_old, &cells, &|c| v.y[c as usize]);
                ys
            }
            None => Vec::new(),
        };
        self.pass = Some(Frozen {
            pass,
            ustar,
            tstar,
            ystar,
        });
        self.passes += 1;
        let r = self.vapour_rows(fl);
        fl.timings.spray.sources += clock.elapsed().as_secs_f64();
        r
    }

    fn after_solve(&mut self, fl: &mut crate::simplec::Flow, _k: usize) -> Result<bool> {
        let clock = std::time::Instant::now();
        let r = self.lag_after_solve(fl);
        fl.timings.spray.sources += clock.elapsed().as_secs_f64();
        r
    }
}

impl TwoWay<'_> {
    /// Gives the density equation the share of every cell the liquid of
    /// `pass` leaves to the gas (D316), at least 1 − `max_liquid_fraction`;
    /// returns the number of cells held there. The density is refreshed, so
    /// the continuity of this iterate takes the gas the liquid pushes out.
    fn make_room(
        &self,
        fl: &mut crate::simplec::Flow,
        pass: &foehncraft_particles::Pass,
    ) -> Result<u32> {
        let volume = self.sp.liquid_volume(&self.env, pass)?;
        let most = self.sp.config().max_displaced();
        let Some(d) = fl.density.as_deref_mut() else {
            return Ok(0);
        };
        let (e, capped) = gas_fraction(&volume, &self.geo.cell_volume, d.rho.len(), most);
        d.set_gas_fraction(Some(e));
        fl.refresh_density()?;
        Ok(capped)
    }

    /// The coupling lag after the solves of an outer iteration, and
    /// whether the passes go on (D252).
    fn lag_after_solve(&mut self, fl: &mut crate::simplec::Flow) -> Result<bool> {
        let Some(fr) = self.pass.as_ref() else {
            return Ok(false);
        };
        // the gas at the spray cells alone (GPU plan G8): the velocity,
        // the temperature and the vapour, in the order of the cells
        let cells = &fr.pass.sources.cells;
        let u_now = velocity_at(fl, cells)?;
        let old: Vec<[f64; 3]> = cells
            .iter()
            .map(|&c| fl_old(&self.u_old, c).unwrap_or([0.0; 3]))
            .collect();
        let mut lag = coupling_lag(&fr.pass.sources, &fr.ustar, &old, &u_now);
        let sc = fl.scalars.as_ref();
        let tb = sc
            .and_then(|sc| sc.energy_phi())
            .filter(|_| fr.tstar.len() == cells.len());
        let yb = self
            .vapour
            .as_ref()
            .filter(|_| fr.ystar.len() == cells.len())
            .and_then(|l| sc.and_then(|sc| sc.field_phi(&l.field)));
        let bufs: Vec<Buf> = [tb, yb].into_iter().flatten().collect();
        let mut at = fl.dev.gather_many(&bufs, cells)?;
        if yb.is_some() {
            let y = at.pop().unwrap_or_default();
            let y_old: Vec<f64> = cells
                .iter()
                .zip(&y)
                .map(|(&c, &yn)| fl_old(&self.y_old, c).unwrap_or(yn))
                .collect();
            lag = lag.max(coupling_lag_vapour(&fr.pass.sources, &fr.ystar, &y_old, &y));
        }
        if tb.is_some() {
            let t = at.pop().unwrap_or_default();
            let t_old: Vec<f64> = cells
                .iter()
                .zip(&t)
                .map(|(&c, &tn)| fl_old(&self.t_old, c).unwrap_or(tn))
                .collect();
            lag = lag.max(coupling_lag_heat(&fr.pass.sources, &fr.tstar, &t_old, &t));
        }
        self.lags.push(lag);
        if self.passes >= self.limit {
            return Ok(false);
        }
        Ok(!self.converged || lag > self.tolerance)
    }
}

/// The share of every cell (`n` of them) the gas fills beside the liquid
/// volumes `liquid` (m³ per cell), at least 1 − `most`, and the number of
/// cells held at that (D316).
fn gas_fraction(liquid: &[(u32, f64)], vol: &[f64], n: usize, most: f64) -> (Vec<f64>, u32) {
    let mut e = vec![1.0; n];
    let mut capped = 0;
    for &(c, v) in liquid {
        let c = c as usize;
        let a = v / vol[c];
        if a > most {
            capped += 1;
        }
        e[c] = 1.0 - a.min(most);
    }
    (e, capped)
}

/// The cell velocities of `fl` at `cells`, in their order (GPU plan G8).
fn velocity_at(fl: &mut crate::simplec::Flow, cells: &[u32]) -> Result<Vec<[f64; 3]>> {
    let u = fl.f.u;
    let v = fl.dev.gather_many(&[u.x, u.y, u.z], cells)?;
    Ok((0..cells.len())
        .map(|j| [v[0][j], v[1][j], v[2][j]])
        .collect())
}

/// What the closing step of a two-way step leaves for the ledger and the
/// health numbers (D244, D254).
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct StepCoupling {
    /// Passes of the step.
    pub passes: u32,
    /// Coupling lag of the last pass.
    pub lag: f64,
    /// The passes ended at the largest number with the lag above the
    /// tolerance.
    pub unconverged: bool,
    /// Momentum the gas received per second, Σ over the spray cells of
    /// E − β (u_new − u*) (N), summed in cell order.
    pub gas_momentum: [f64; 3],
    /// Power of that source on the gas, Σ u_new · S (W).
    pub gas_power: f64,
    /// Heat the gas received per second, Σ over the spray cells of
    /// Q − G (T_new − T*) (W), summed in cell order (SP2b).
    pub gas_heat: f64,
    /// Largest Δt/τ of the gas temperature in a spray cell,
    /// G Δt / (ρ c_p V) (SP2b, D254 (3)).
    pub coupling_heat_max: f64,
    /// Whether the step exchanged heat (an energy equation).
    #[serde(skip)]
    pub heat: bool,
    /// The momentum books of the parcels (kg m/s over the step).
    #[serde(skip)]
    pub books: foehncraft_particles::StepBooks,
    /// Largest Δt/τ of the gas momentum in a spray cell, β Δt / (ρ V) (D254 (3)).
    pub coupling_max: f64,
    /// Share of the spray cells with Δt/τ above 1.
    pub coupling_share: f64,
    /// Largest liquid volume fraction of a cell (D254 (5)).
    pub liquid_fraction_max: f64,
    /// Largest liquid volume fraction the gas equations took, and the cells
    /// held at `max_liquid_fraction` (D316, `liquid_volume =
    /// "displaces-gas"`).
    pub liquid_share_max: f64,
    /// See `liquid_share_max`.
    pub liquid_capped_cells: u32,
    /// Most parcels in one cell.
    pub parcels_per_cell_max: u32,
    /// Whether the step evaporated liquid into the gas (SP5).
    #[serde(skip)]
    pub vapour: bool,
    /// Vapour the gas received per second, Σ over the spray cells of
    /// (E − β (Y_new − Y*)) / Δt (kg/s), summed in cell order (SP5).
    pub gas_vapour: f64,
    /// The mass the continuity took per second (kg/s): S_v of the iterate
    /// before the last pressure solve; less `gas_vapour` it is the lag of
    /// the mass source (zero when the passes have converged).
    pub gas_mass: f64,
    /// The energy the gas received per second in the form of its own
    /// energy equation (W): the heat and the vapour of the pass with the
    /// enthalpy the vapour brings, as the balance of the energy equation
    /// sees it; less `gas_heat` it is the term `spray vapour enthalpy` of
    /// the ledger (the change from the liquid's to the gas's reference).
    pub gas_energy: f64,
    /// Latent heat of the vapour the gas received per second (W; evaporation
    /// positive, condensation negative): the vapour of each cell after the
    /// closing step times the mean L(T_p) of its records. A part
    /// of the heat exchange, listed in the ledger, not summed.
    pub gas_latent: f64,
    /// Largest Δt/τ of the vapour of a spray cell, β Δt / (ρ V) (SP5,
    /// D254 (3)).
    pub coupling_vapour_max: f64,
    /// Cells where the saturation limiter acted on the last pass (D253).
    pub limiter_cells: u32,
    /// The vapour it held back per second (kg/s).
    pub limiter_mass: f64,
    /// Work of the parcels' eddies on the turbulence of the gas per second
    /// (W; D330, with `[spray.coupling] turbulence = "dispersion-work"`,
    /// else 0): negative, what the drops take out of k.
    pub gas_turbulence: f64,
    /// The fog's handover to parcels in the step (fog track C3, D400).
    #[serde(skip)]
    pub fog: FogStep,
}

/// The fog's handover to parcels in one step (fog track C3, D400).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FogStep {
    /// The case hands fog over (the rows are booked, zero or not).
    pub on: bool,
    /// The books of the parcels made (over the step).
    pub books: foehncraft_particles::FogBooks,
    /// The mass the continuity of the gas gave up (kg/s, ≤ 0).
    pub gas_mass: f64,
    /// The enthalpy the gas gave up with it as its energy equation (in
    /// h_s) sees it (W, ≤ 0).
    pub gas_energy: f64,
}

/// The scalar field of the vapour of an evaporating spray, if set (SP5).
fn vapour_field(fl: &crate::simplec::Flow) -> Option<String> {
    fl.scalars
        .as_ref()?
        .spray_species()
        .map(|s| s.vapour.clone())
}

/// The closing step of a two-way step (D250): the parcels receive what the
/// gas gave up, the pass is committed, and the books of the step are
/// returned.
pub fn close(
    sp: &mut foehncraft_particles::Spray,
    env: &foehncraft_particles::Env,
    fl: &mut crate::simplec::Flow,
    done: Passes,
) -> Result<StepCoupling> {
    fl.spray_momentum = None;
    let Passes {
        passes,
        lag,
        unconverged,
        last,
        limited,
        capped,
    } = done;
    let Some(Frozen {
        pass,
        ustar,
        tstar,
        ystar,
    }) = last
    else {
        return Ok(StepCoupling::default());
    };
    // the gas of the new level at the spray cells alone (GPU plan G8), in
    // the order of the cells of the sources: the temperature with c_p, the
    // vapour (SP5) and the velocity
    let cells = &pass.sources.cells;
    let heat = match fl.scalars.as_ref() {
        Some(sc) if tstar.len() == cells.len() => sc.energy_gas_at(fl.dev.as_mut(), cells)?,
        _ => None,
    };
    let y_new: Option<Vec<f64>> = match (fl.scalars.as_ref(), vapour_field(fl)) {
        (Some(sc), Some(name)) if ystar.len() == cells.len() => match sc.field_phi(&name) {
            Some(b) => fl.dev.gather_many(&[b], cells)?.pop(),
            None => None,
        },
        _ => None,
    };
    let (gas_mass, gas_energy) = match (fl.spray_mass.as_ref(), fl.scalars.as_ref()) {
        (Some(rows), Some(sc)) if y_new.is_some() => (
            rows.iter().map(|r| r.1).exact_sum(),
            sc.energy_spray_total_on(fl.dev.as_mut())?.unwrap_or(0.0),
        ),
        _ => (0.0, 0.0),
    };
    let u_new = velocity_at(fl, cells)?;
    let phys = fl.physics();
    let dt = pass.dt;
    let src = pass.sources.clone();
    let du = |c: u32| -> foehncraft_particles::Delta {
        match src.find(c) {
            Some(j) => {
                let u = u_new[j];
                let dtemp = heat.as_ref().map_or(0.0, |h| h.0[j] - tstar[j]);
                foehncraft_particles::Delta {
                    u: [u[0] - ustar[j][0], u[1] - ustar[j][1], u[2] - ustar[j][2]],
                    t: dtemp,
                    y: y_new.as_ref().map_or(0.0, |y| y[j] - ystar[j]),
                }
            }
            None => foehncraft_particles::Delta::default(),
        }
    };
    let mut out = StepCoupling {
        passes,
        lag,
        unconverged,
        limiter_cells: limited.0,
        limiter_mass: limited.1,
        liquid_capped_cells: capped,
        ..Default::default()
    };
    if let Some(e) = &phys.gas_fraction {
        out.liquid_share_max = e.iter().fold(0.0, |m, e| f64::max(m, 1.0 - e));
    }
    let (mut above, vol) = (0usize, &env.geo.cell_volume);
    out.heat = heat.is_some();
    out.vapour = y_new.is_some();
    let mut vap = Vec::new();
    let mut lat = Vec::new();
    for (j, &c) in src.cells.iter().enumerate() {
        let dl = du(c);
        let (d, dtemp) = (dl.u, dl.t);
        let u = u_new[j];
        if out.vapour {
            let v = vapour_source(&src, j, 0.0, dl.y, dt);
            vap.push(v);
            // the vapour after the closing step at the cell's mean latent
            // heat of its records
            if src.vapour_abs[j] > 0.0 {
                lat.push(src.latent_abs[j] / src.vapour_abs[j] * v);
            }
            let m = phys.rho_at(c as usize) * vol[c as usize];
            out.coupling_vapour_max = out.coupling_vapour_max.max(src.vapour_slope[j] / m);
        }
        if let Some(h) = &heat {
            out.gas_heat +=
                (src.heat[j] - src.heat_slope[j] * dtemp - src.vapour_slope_h[j] * dl.y) / dt;
            let cap = phys.rho_at(c as usize) * h.1[j] * vol[c as usize];
            out.coupling_heat_max = out.coupling_heat_max.max(src.heat_slope[j] / cap);
        }
        let mut s = [0.0; 3];
        for k in 0..3 {
            s[k] = (src.impulse[j][k] - src.slope[j] * d[k]) / dt;
            out.gas_momentum[k] += s[k];
        }
        out.gas_power += u[0] * s[0] + u[1] * s[1] + u[2] * s[2];
        let cn = src.slope[j] / (phys.rho_at(c as usize) * vol[c as usize]);
        out.coupling_max = out.coupling_max.max(cn);
        if cn > 1.0 {
            above += 1;
        }
    }
    if !src.cells.is_empty() {
        out.coupling_share = above as f64 / src.cells.len() as f64;
    }
    if sp.config().coupling.turbulence == foehncraft_particles::TurbulenceCoupling::DispersionWork {
        out.gas_turbulence = src.turb.iter().exact_sum() / dt;
    }
    if out.vapour {
        out.gas_vapour = vap.iter().exact_sum();
        out.gas_latent = lat.iter().exact_sum();
        out.gas_mass = gas_mass;
        out.gas_energy = gas_energy;
    }
    out.books = sp.commit(env, pass, Some(&du));
    for (c, n, v) in sp.cell_loading() {
        out.parcels_per_cell_max = out.parcels_per_cell_max.max(n);
        out.liquid_fraction_max = out.liquid_fraction_max.max(v / vol[c as usize]);
    }
    Ok(out)
}

/// Pair ids of the gas-parcel momentum exchange in the ledger (D244).
pub const PAIR_MOMENTUM: [u32; 3] = [2801, 2802, 2803];

/// Pair id of the gas-parcel heat exchange in the ledger (SP2b).
pub const PAIR_HEAT: u32 = 2804;

/// Pair id of the vapour, the gas-parcel mass exchange, in the ledger
/// (SP5).
pub const PAIR_VAPOUR: u32 = 2805;

/// Pair id of the fog's liquid handed over to parcels, mass (C3, D400).
pub const PAIR_FOG_MASS: u32 = 2806;

/// Pair id of the fog's liquid handed over to parcels, enthalpy in the
/// parcels' reference (C3, D400).
pub const PAIR_FOG_ENTHALPY: u32 = 2807;

/// The ledger rows of a two-way spray at a state (D119, D244): the gas side
/// of the momentum exchange on the momentum accounts of the domain (which
/// hold only this term, so their imbalance is the force of the walls and
/// boundaries on the gas), its power on the kinetic energy, and the
/// accounts of the parcel momentum, which close to round-off. `c` is the
/// coupling of the step that ended at this state (`None` at the start);
/// `fog`: the case hands fog over to parcels (C3, D400).
pub fn book(
    r: &mut crate::balance::Rates,
    sp: &foehncraft_particles::Spray,
    c: Option<&StepCoupling>,
    dt: f64,
    gas_momentum: [f64; 3],
    energy: bool,
    fog: bool,
) {
    use crate::balance::{Account, StepRule, Term, TermKind, names};
    let z = StepCoupling::default();
    let c = c.unwrap_or(&z);
    // the fog's handover rows (C3, D400) at every state of a case that
    // hands over, the start included, so that the terms of a step pair up
    let fog_on = fog || c.fog.on;
    let per = |x: f64| if dt > 0.0 { x / dt } else { 0.0 };
    let b = &c.books;
    let content = sp.momentum();
    for k in 0..3 {
        let mut g = Account::new(names::MOMENTUM[k], "kg m/s");
        g.content = Some(gas_momentum[k]);
        g.terms.push(
            Term::volume("spray drag", TermKind::Exchange, c.gas_momentum[k])
                .rule(StepRule::End)
                .paired(PAIR_MOMENTUM[k]),
        );
        r.book(g);
        let mut a = Account::new(&format!("parcel {}", names::MOMENTUM[k]), "kg m/s");
        a.region = "parcels".into();
        a.content = Some(content[k]);
        for (name, v) in [
            ("weight", per(b.gravity[k])),
            ("injected", per(b.injected[k])),
            ("left the flow", per(b.removed[k])),
            ("walls", per(b.walls[k])),
        ] {
            a.terms
                .push(Term::volume(name, TermKind::Source, v).rule(StepRule::End));
        }
        a.terms.push(
            Term::volume("from the gas", TermKind::Exchange, -c.gas_momentum[k])
                .rule(StepRule::End)
                .paired(PAIR_MOMENTUM[k]),
        );
        if fog_on {
            // the momentum the handed-over liquid had in the gas (the gas's
            // momentum equation keeps no sink for it: its account sees it
            // with the force of the walls)
            a.terms.push(
                Term::volume(
                    names::FOG_TO_PARCELS_IN,
                    TermKind::Source,
                    per(c.fog.books.momentum[k]),
                )
                .rule(StepRule::End),
            );
        }
        r.book(a);
    }
    let mut ke = Account::new(names::KINETIC, "J");
    ke.terms
        .push(Term::volume("spray drag power", TermKind::Source, c.gas_power).rule(StepRule::End));
    r.book(ke);
    // the vapour (SP5): the gas mass receives what the parcels lose; the
    // continuity took the source of the iterate before the last pressure
    // solve, the difference is the lag of the mass source
    let evap = sp.evaporates();
    if evap {
        let mut m = Account::new(names::MASS, "kg");
        m.terms.push(
            Term::volume("spray vapour", TermKind::Exchange, c.gas_vapour)
                .rule(StepRule::End)
                .paired(PAIR_VAPOUR),
        );
        m.terms.push(
            Term::volume(
                "spray vapour lag",
                TermKind::Source,
                c.gas_mass - c.gas_vapour,
            )
            .rule(StepRule::End),
        );
        if fog_on {
            m.terms.push(
                Term::volume(names::FOG_TO_PARCELS, TermKind::Exchange, c.fog.gas_mass)
                    .rule(StepRule::End)
                    .paired(PAIR_FOG_MASS),
            );
        }
        r.book(m);
        let mut a = Account::new("parcel mass", "kg");
        a.region = "parcels".into();
        a.content = Some(sp.mass_in_flow_by_id());
        for (name, v) in [
            ("injected", per(b.mass[3])),
            ("left the flow", per(b.mass[4])),
        ] {
            a.terms
                .push(Term::volume(name, TermKind::Source, v).rule(StepRule::End));
        }
        a.terms.push(
            Term::volume("to the gas", TermKind::Exchange, -c.gas_vapour)
                .rule(StepRule::End)
                .paired(PAIR_VAPOUR),
        );
        if fog_on {
            a.terms.push(
                Term::volume(
                    names::FOG_TO_PARCELS_IN,
                    TermKind::Exchange,
                    per(c.fog.books.mass),
                )
                .rule(StepRule::End)
                .paired(PAIR_FOG_MASS),
            );
        }
        r.book(a);
    }
    if !energy {
        return;
    }
    // the heat (SP2b): the gas side on the thermal account of the energy
    // equation, the parcels' sensible enthalpy in an account of its own
    let mut th = Account::new(names::THERMAL, "J");
    th.terms.push(
        Term::volume(names::SPRAY_HEAT, TermKind::Exchange, c.gas_heat)
            .rule(StepRule::End)
            .paired(PAIR_HEAT),
    );
    if evap {
        // the heat and the vapour enthalpy arrive in the parcels' reference
        // (the liquid at 0 K); the energy equation of the gas has its own:
        // the difference, with the enthalpy the added mass carries out of
        // the boundaries
        th.terms.push(
            Term::volume(
                "spray vapour enthalpy",
                TermKind::Source,
                c.gas_energy - c.gas_heat,
            )
            .rule(StepRule::End),
        );
        // the latent heat inside the exchange (listed, not summed)
        th.terms.push(
            Term::volume(names::SPRAY_LATENT, TermKind::Internal, c.gas_latent).rule(StepRule::End),
        );
    }
    if fog_on {
        // the fog's liquid handed over (C3, D400): in the parcels'
        // reference (m c_l T), and the difference to what the energy
        // equation of the gas gave up (−m h_s,l(T)), as for the vapour
        let h = per(c.fog.books.enthalpy);
        th.terms.push(
            Term::volume(names::FOG_TO_PARCELS, TermKind::Exchange, -h)
                .rule(StepRule::End)
                .paired(PAIR_FOG_ENTHALPY),
        );
        th.terms.push(
            Term::volume(
                names::FOG_TO_PARCELS_ENTHALPY,
                TermKind::Source,
                c.fog.gas_energy + h,
            )
            .rule(StepRule::End),
        );
    }
    r.book(th);
    let [_, _, _, injected, removed] = b.enthalpy;
    let mut a = Account::new(names::PARCEL_ENTHALPY, "J");
    a.region = "parcels".into();
    a.content = Some(sp.enthalpy());
    for (name, v) in [("injected", per(injected)), ("left the flow", per(removed))] {
        a.terms
            .push(Term::volume(name, TermKind::Source, v).rule(StepRule::End));
    }
    a.terms.push(
        Term::volume("from the gas", TermKind::Exchange, -c.gas_heat)
            .rule(StepRule::End)
            .paired(PAIR_HEAT),
    );
    if fog_on {
        a.terms.push(
            Term::volume(
                names::FOG_TO_PARCELS_IN,
                TermKind::Exchange,
                per(c.fog.books.enthalpy),
            )
            .rule(StepRule::End)
            .paired(PAIR_FOG_ENTHALPY),
        );
    }
    r.book(a);
}

/// Σ ρ u V of the gas, in cell order (kg m/s).
pub fn gas_momentum(sol: &Solution, vol: &[f64]) -> [f64; 3] {
    let mut m = [0.0; 3];
    for (c, &v) in vol.iter().enumerate().take(sol.disc.n_cells) {
        let u = sol.state.u.get(c);
        let r = sol.phys.rho_at(c) * v;
        for k in 0..3 {
            m[k] += r * u[k];
        }
    }
    m
}
