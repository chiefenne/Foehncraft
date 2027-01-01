//! The case of each solver out of a pour file.

use super::file::{Plan, Solver};
use super::{Result, bad};
use foehncraft_sph::nozzle::{Nozzle, Track};
use foehncraft_sph::rheology::{Model, RheologySection};
use foehncraft_sph::shape::ShapeSpec;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use toml::{Table, Value};

/// What the mesh of the volume of fluid needs behind an opening (cells).
const TUBE: f64 = 8.0;

/// The height of liquid, in cells, whose weight presses the air out of the
/// cells at the surface at the full rate.
const VENTING: f64 = 5.0;

fn table(v: &impl serde::Serialize) -> Result<Table> {
    Table::try_from(v).map_err(|e| super::error(e.to_string()))
}

fn numbers(v: impl IntoIterator<Item = f64>) -> Value {
    Value::Array(v.into_iter().map(Value::Float).collect())
}

/// Lays the keys of `over` over those of `t`; lists and values are
/// replaced, tables joined.
fn lay(t: &mut Table, over: &Table) {
    for (k, v) in over {
        match (t.get_mut(k), v) {
            (Some(Value::Table(a)), Value::Table(b)) => lay(a, b),
            _ => {
                t.insert(k.clone(), v.clone());
            }
        }
    }
}

/// A path of the pour file as one that holds from any folder.
fn whole(base: &Path, f: &Path) -> Result<PathBuf> {
    std::path::absolute(base.join(f)).map_err(|e| super::error(format!("{}: {e}", f.display())))
}

impl Plan {
    /// The case file of a solver.
    pub fn case(&self, solver: Solver) -> Result<String> {
        let (mut t, over) = match solver {
            Solver::Particles => (self.particle_case()?, &self.file.native.particles),
            Solver::Vof => (self.flow_case()?, &self.file.native.vof),
        };
        lay(&mut t, over);
        let text = toml::to_string(&t).map_err(|e| super::error(e.to_string()))?;
        Ok(format!(
            "# Written by `pour.plan` from the pour file `{}`.\n{text}",
            self.name
        ))
    }

    fn target_shape(&self) -> Result<ShapeSpec> {
        let mut s = self.file.target.shape.clone();
        if let ShapeSpec::Surface { file, .. } = &mut s {
            *file = whole(&self.base, file)?;
        }
        Ok(s)
    }

    /// The box around the openings all along their paths and `back` behind
    /// them.
    fn tubes(&self, back: f64) -> [[f64; 3]; 2] {
        let p = &self.file.pour;
        let mut out = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for m in &self.mouths {
            let wide = m.half(p.dimension == 2);
            let wide = wide.0.max(wide.1) + 2.0 * p.resolution;
            for q in m.way.points() {
                for c in &m.mouths.centres {
                    for d in 0..p.dimension {
                        let x = q[d + 1] + c[d];
                        let behind = x - back * m.mouths.direction[d];
                        out[0][d] = out[0][d].min(x - wide).min(behind - wide);
                        out[1][d] = out[1][d].max(x + wide).max(behind + wide);
                    }
                }
            }
        }
        out
    }

    /// The nozzles with whole paths of their files.
    fn nozzles(&self) -> Result<Vec<Nozzle>> {
        let mut out = self.file.nozzle.clone();
        for n in &mut out {
            if let Some(Track::File(file)) = &mut n.path {
                *file = whole(&self.base, file)?;
            }
        }
        Ok(out)
    }

    fn particle_case(&self) -> Result<Table> {
        let (f, p) = (&self.file, &self.file.pour);
        let (dx, [mut lo, mut hi]) = (p.resolution, p.region);
        // the plugs of the nozzles stand in the domain too
        let reach = self.tubes(8.0 * dx);
        for d in 0..p.dimension {
            lo[d] = lo[d].min(reach[0][d]);
            hi[d] = hi[d].max(reach[1][d]);
        }
        if p.dimension == 2 {
            (lo[2], hi[2]) = (-1.0, 1.0);
        }
        // the first material is that of `[fluid]`
        let first = &self.mouths[0].material;
        let mut nozzles = self.nozzles()?;
        for (n, m) in nozzles.iter_mut().zip(&self.mouths) {
            n.fluid = (m.material != *first).then(|| m.material.clone());
        }
        let mut t = Table::new();
        t.insert("case_format".into(), "sph-0.2".into());
        let mut sph = Table::new();
        sph.insert("name".into(), self.name.clone().into());
        sph.insert("dimension".into(), (p.dimension as i64).into());
        sph.insert("spacing".into(), dx.into());
        sph.insert("walls".into(), "no-slip".into());
        // the time step does not fall with the viscosity, and the load on
        // the target is smooth
        sph.insert("viscous".into(), "implicit".into());
        sph.insert("gravity".into(), numbers(self.gravity));
        sph.insert(
            "domain".into(),
            Value::Array(vec![numbers(lo), numbers(hi)]),
        );
        t.insert("sph".into(), sph.into());
        for (name, m) in &f.materials {
            if name == first {
                t.insert("fluid".into(), table(m)?.into());
            } else if self.mouths.iter().any(|n| n.material == *name) {
                let all = (t.entry("fluids")).or_insert_with(|| Table::new().into());
                if let Value::Table(all) = all {
                    all.insert(name.clone(), table(m)?.into());
                }
            }
        }
        let mut wall = table(&self.target_shape()?)?;
        wall.insert("name".into(), "target".into());
        t.insert("wall".into(), Value::Array(vec![wall.into()]));
        let nozzles: Result<Vec<Value>> = (nozzles.iter()).map(|n| Ok(table(n)?.into())).collect();
        t.insert("nozzle".into(), nozzles?.into());
        let mut time = Table::new();
        time.insert("end".into(), p.end.into());
        t.insert("time".into(), time.into());
        let mut out = Table::new();
        out.insert("particles_every".into(), self.every().into());
        out.insert("monitor_every".into(), (0.1 * self.every()).into());
        t.insert("output".into(), out.into());
        Ok(t)
    }

    /// Whether the target is the floor of the region: a box that carries
    /// all of it. Its upper side then.
    pub fn floor(&self) -> Option<f64> {
        let ShapeSpec::Box { lower, upper } = &self.file.target.shape else {
            return None;
        };
        let ([lo, hi], up) = (self.file.pour.region, self.up);
        let all = (0..up).all(|d| lower[d] <= lo[d] && upper[d] >= hi[d]);
        (all && lower[up] <= lo[up].max(lower[up]) && upper[up] < hi[up]).then_some(upper[up])
    }

    /// The box of the mesh of the volume of fluid and its cells.
    fn mesh(&self) -> Result<([f64; 3], [f64; 3], [usize; 3])> {
        let (p, up) = (&self.file.pour, self.up);
        let [mut lo, mut hi] = p.region;
        if let Some(h) = self.floor() {
            lo[up] = h;
        }
        // the tubes of the nozzles stand in the mesh, all along their paths
        let reach = self.tubes(TUBE * p.resolution);
        for d in 0..p.dimension {
            let floor = d == up && self.floor().is_some();
            if !floor {
                lo[d] = lo[d].min(reach[0][d]);
            }
            hi[d] = hi[d].max(reach[1][d]);
        }
        if p.dimension == 2 {
            // one metre of depth
            (lo[2], hi[2]) = (0.0, 1.0);
        }
        let mut n = [1; 3];
        for d in 0..p.dimension {
            // (cubes, from the floor on)
            let k = ((hi[d] - lo[d]) / p.resolution - 1e-6).ceil().max(1.0);
            n[d] = k as usize;
            let more = lo[d] + k * p.resolution - hi[d];
            if d != up {
                lo[d] -= 0.5 * more;
            }
            hi[d] = lo[d] + k * p.resolution;
        }
        Ok((lo, hi, n))
    }

    fn flow_case(&self) -> Result<Table> {
        let (f, p, up) = (&self.file, &self.file.pour, self.up);
        let name = &self.mouths[0].material;
        if self.mouths.iter().any(|m| m.material != *name) {
            return bad(
                "the nozzles pour several materials: the volume of fluid takes one so far; use the particles",
            );
        }
        let m = &f.materials[name];
        let (lo, hi, n) = self.mesh()?;
        let side = |d: usize, k: &str| format!("{}{k}", ["x", "y", "z"][d]);
        let (top, bottom) = (side(up, "max"), side(up, "min"));
        let mut s = String::from("case_format = \"0.8\"\n");
        let list = |v: [f64; 3]| format!("[{:?}, {:?}, {:?}]", v[0], v[1], v[2]);
        // The whole viscous stress and four outer iterations: without them
        // a run of 5 Pa s becomes unstable once the nozzles are shut and the
        // last thread gets as thin as a cell. The solver takes the whole
        // stress only with a flow law: a viscosity is the power law of
        // index 1.
        // (writing to a string does not fail)
        let _ = write!(
            s,
            "[mesh.generate]\ntype = \"hex\"\ndimension = {}\nlower = {}\nupper = {}\ncells = {n:?}\n\
             [fluid]\ndensity = {:?}\nviscosity = {:?}\noperating_pressure = 101325.0\n\
             [gravity]\nvector = {}\n\
             [vof]\nscheme = \"thinc\"\nsurface_tension = {:?}\nfull_stress = true\n\
             [[vof.phase]]\nname = \"{name}\"\ndensity = {:?}\n\
             [[vof.phase]]\nname = \"air\"\ndensity = {:?}\nviscosity = {:?}\n",
            p.dimension,
            list(lo),
            list(hi),
            f.air.density,
            f.air.viscosity,
            list(self.gravity),
            m.surface_tension,
            m.density,
            f.air.density,
            f.air.viscosity,
        );
        let open = "type = \"static-pressure-outlet\"\npressure = 101325.0\n";
        let floor = self.floor().is_some();
        let mut sides = vec![top];
        for d in 0..up {
            sides.extend(["min", "max"].map(|k| side(d, k)));
        }
        if !floor {
            sides.push(bottom.clone());
        }
        for b in &sides {
            let _ = write!(s, "[boundary.{b}]\n{open}");
        }
        if floor {
            let _ = write!(s, "[boundary.{bottom}]\ntype = \"wall\"\n");
        }
        if p.dimension == 2 {
            s.push_str(
                "[boundary.zmin]\ntype = \"symmetry\"\n[boundary.zmax]\ntype = \"symmetry\"\n",
            );
        }
        let wall = if floor { bottom.as_str() } else { "target" };
        // Liquid that lands shuts a film of air a cell thick in between it
        // and the surface. Real air drains out below; on the mesh the film
        // stays, carries the liquid like a cushion, and the pour spreads too
        // fast. So the surface lets the air out of the cells at it, at the
        // full rate under a few cells of liquid.
        let g = self.gravity.iter().map(|g| g * g).sum::<f64>().sqrt();
        let venting = (VENTING * p.resolution * m.density * g).max(1.0);
        // A cell never vents faster than in four steps at the largest
        // Courant number of a thread that falls through the whole region:
        // a vent of so many steps alone gets faster as the step gets
        // shorter, and shortens the step in turn.
        let fall = (0..3).map(|i| (self.gravity[i] * (p.region[1][i] - p.region[0][i])).abs());
        let fall = (2.0 * fall.sum::<f64>()).sqrt();
        let least = if fall > 0.0 {
            2.0 * p.resolution / fall
        } else {
            0.0
        };
        let sides = format!("{sides:?}");
        let _ = write!(
            s,
            "[solver]\nalgorithm = \"piso\"\nouter_iterations = 4\nlog_every = 200\n\
             [time]\nscheme = \"bdf1\"\ntime_step = {:?}\nend_time = {:?}\nadaptive = true\nmax_cfl = 0.5\nmax_time_step = {:?}\n\
             [output]\nfields_interval = {:?}\n\
             [[monitor]]\nname = \"load\"\nquantity = \"force\"\nboundaries = [\"{wall}\"]\n\
             [[monitor]]\nname = \"out_mass\"\nquantity = \"mass_flow\"\nboundaries = {sides}\n\
             [[monitor]]\nname = \"out_volume\"\nquantity = \"volume_flow\"\nboundaries = {sides}\n\
             [monitors]\nevery = 1\n\
             [verification]\nrequire_convergence = false\n\
             [vof.venting]\nwalls = [\"{wall}\"]\npressure_scale = {venting:?}\ntime = {least:?}\nopen = true\n",
            1e-3 * self.every(),
            p.end,
            0.05 * self.every(),
            self.every(),
        );
        let mut t: Table = toml::from_str(&s).map_err(|e| super::error(e.to_string()))?;
        let law = m.rheology.clone().unwrap_or_else(|| RheologySection {
            model: Model::PowerLaw,
            consistency: Some(m.viscosity),
            index: Some(1.0),
            ..RheologySection::default()
        });
        let law = table(&law)?;
        if let Some(Value::Array(phases)) = (t.get_mut("vof")).and_then(|v| v.get_mut("phase"))
            && let Some(Value::Table(liquid)) = phases.first_mut()
        {
            liquid.insert("rheology".into(), law.into());
        }
        if let Some(Value::Table(v)) = t.get_mut("vof") {
            let nozzles: Result<Vec<Value>> = (self.nozzles()?.iter_mut())
                .map(|n| {
                    n.fluid = None;
                    Ok(table(n)?.into())
                })
                .collect();
            v.insert("nozzle".into(), nozzles?.into());
        }
        if !floor {
            let mut body = table(&self.target_shape()?)?;
            body.insert("name".into(), "target".into());
            if let Some(c) = body.remove("center") {
                body.insert("centre".into(), c);
            }
            let mut cut = Table::new();
            cut.insert("method".into(), "cut".into());
            cut.insert("body".into(), Value::Array(vec![body.into()]));
            t.insert("immersed".into(), cut.into());
            if let Some(Value::Table(b)) = t.get_mut("boundary") {
                let mut w = Table::new();
                w.insert("type".into(), "wall".into());
                b.insert("target".into(), w.into());
            }
        }
        Ok(t)
    }
}
