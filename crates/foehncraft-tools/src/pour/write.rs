//! The case of each solver out of a pour file.

use super::file::{Mouth, Plan, Solver};
use super::{Result, bad};
use foehncraft_sph::nozzle::{Opening, Track};
use foehncraft_sph::rheology::{Model, RheologySection};
use foehncraft_sph::shape::ShapeSpec;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use toml::{Table, Value};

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

    fn particle_case(&self) -> Result<Table> {
        let (f, p) = (&self.file, &self.file.pour);
        let (dx, [mut lo, mut hi]) = (p.resolution, p.region);
        // the plugs of the nozzles stand in the domain too
        let back = 8.0 * dx;
        for m in &self.mouths {
            let wide = m.half(p.dimension == 2);
            let wide = wide.0.max(wide.1) + 2.0 * dx;
            for q in m.way.points() {
                for c in &m.mouths.centres {
                    for d in 0..p.dimension {
                        let x = q[d + 1] + c[d];
                        let behind = x - back * m.mouths.direction[d];
                        lo[d] = lo[d].min(x - wide).min(behind - wide);
                        hi[d] = hi[d].max(x + wide).max(behind + wide);
                    }
                }
            }
        }
        if p.dimension == 2 {
            (lo[2], hi[2]) = (-1.0, 1.0);
        }
        // the first material is that of `[fluid]`
        let first = &self.mouths[0].material;
        let mut nozzles = f.nozzle.clone();
        for (n, m) in nozzles.iter_mut().zip(&self.mouths) {
            n.fluid = (m.material != *first).then(|| m.material.clone());
            if let Some(Track::File(file)) = &mut n.path {
                *file = whole(&self.base, file)?;
            }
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
        // the nozzles are openings in the lid
        let mut lid = None;
        for m in &self.mouths {
            let n = &m.nozzle.name;
            let [at] = m.way.points() else {
                return bad(format!(
                    "nozzle `{n}` moves: the volume of fluid takes nozzles at rest so far; use the particles"
                ));
            };
            if m.mouths.direction[up] > -0.999_999 {
                return bad(format!(
                    "nozzle `{n}` is tilted: the volume of fluid takes nozzles that point down so far; use the particles"
                ));
            }
            let z = at[up + 1];
            if lid.is_some_and(|l: f64| (l - z).abs() > 1e-9 * (hi[up] - lo[up])) {
                return bad(
                    "the nozzles lie at different heights: the volume of fluid takes them in one plane so far; use the particles",
                );
            }
            lid = Some(z);
        }
        hi[up] = lid.unwrap_or(hi[up]);
        if p.dimension == 2 {
            // one metre of depth
            (lo[2], hi[2]) = (0.0, 1.0);
        }
        let mut n = [1; 3];
        for d in 0..p.dimension {
            if hi[d] - lo[d] < 2.0 * p.resolution {
                return bad(
                    "the region between the target and the nozzles is thinner than two cells",
                );
            }
            n[d] = ((hi[d] - lo[d]) / p.resolution).round() as usize;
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
        let (fill, speed, tables) = self.lid(lo, hi, n, m.density)?;
        let side = |d: usize, k: &str| format!("{}{k}", ["x", "y", "z"][d]);
        let (top, bottom) = (side(up, "max"), side(up, "min"));
        let mut velocity = ["\"0\"".to_string(), "\"0\"".into(), "\"0\"".into()];
        velocity[up] = format!("\"{speed}\"");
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
             [vof.inflow]\n{top} = \"{fill}\"\n\
             [[vof.phase]]\nname = \"{name}\"\ndensity = {:?}\n\
             [[vof.phase]]\nname = \"air\"\ndensity = {:?}\nviscosity = {:?}\n{tables}\
             [boundary.{top}]\ntype = \"velocity-inlet\"\nvelocity = [{}]\n",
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
            velocity.join(", "),
        );
        let open = "type = \"static-pressure-outlet\"\npressure = 101325.0\n";
        let floor = self.floor().is_some();
        let mut sides = Vec::new();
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
             [vof.venting]\nwalls = [\"{wall}\"]\npressure_scale = {venting:?}\nopen = true\n",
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

    /// The lid of the mesh: the share of liquid in what comes in, its
    /// speed, and the tables of the flows. The speed of an opening is its
    /// flow over the density and the area that its faces have on this mesh,
    /// so that the volume that comes in is that of the flow.
    fn lid(
        &self,
        lo: [f64; 3],
        hi: [f64; 3],
        n: [usize; 3],
        density: f64,
    ) -> Result<(String, String, String)> {
        let planar = self.up == 1;
        let h = [0, 1, 2].map(|d| (hi[d] - lo[d]) / n[d] as f64);
        let face = if planar { h[0] } else { h[0] * h[1] };
        let rim = h[0];
        let (mut fill, mut speed) = (Vec::new(), Vec::new());
        let mut tables = String::new();
        for (k, m) in self.mouths.iter().enumerate() {
            let at = m.way.at(0.0);
            let mut each = Vec::new();
            for c in &m.mouths.centres {
                let at = [0, 1, 2].map(|d| at[d] + c[d]);
                let (depth, one) = opening(m, at, planar);
                let cells = |d: usize| {
                    let (half, wide) = m.half(planar);
                    let reach = half.hypot(wide) + rim;
                    let first = ((at[d] - reach - lo[d]) / h[d]).floor().max(0.0) as usize;
                    let last = ((at[d] + reach - lo[d]) / h[d]).ceil().max(0.0) as usize;
                    first..last.min(n[d])
                };
                let share = |x: [f64; 3]| (0.5 + one(x) / rim).clamp(0.0, 1.0);
                let middle = |d: usize, i: usize| lo[d] + (i as f64 + 0.5) * h[d];
                let mut area = 0.0;
                for i in cells(0) {
                    if planar {
                        area += face * share([middle(0, i), at[1], 0.0]);
                    } else {
                        for j in cells(1) {
                            area += face * share([middle(0, i), middle(1, j), at[2]]);
                        }
                    }
                }
                if area <= 0.0 {
                    return bad(format!(
                        "an opening of the nozzle `{}` lies outside the region",
                        m.nozzle.name
                    ));
                }
                fill.push(format!("clamp(0.5 + ({depth})/{rim:?}, 0, 1)"));
                each.push(format!(
                    "if(0.5 + ({depth})/{rim:?} > 0, {:?}, 0)",
                    1.0 / (density * area)
                ));
            }
            speed.push(format!("flow_{k}(t)*({})", each.join(" + ")));
            // the points of a table must rise: a step takes a moment
            let (mut x, mut y): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
            for [t, q] in m.rate.points() {
                let after = x
                    .last()
                    .map_or(f64::NEG_INFINITY, |l| l + 1e-7 * self.file.pour.end);
                x.push(t.max(after));
                y.push(*q);
            }
            if x.len() == 1 {
                x.push(x[0] + self.file.pour.end.max(1.0));
                y.push(y[0]);
            }
            let _ = writeln!(tables, "[tables.flow_{k}]\nx = {x:?}\ny = {y:?}");
        }
        Ok((
            format!("min(1, {})", fill.join(" + ")),
            format!("-({})", speed.join(" + ")),
            tables,
        ))
    }
}

/// How deep a point lies in an opening about `at`, as an expression and as a
/// function.
fn opening(m: &Mouth, at: [f64; 3], planar: bool) -> (String, impl Fn([f64; 3]) -> f64) {
    let (e, f) = (m.mouths.along, m.mouths.across);
    let (half, wide) = m.half(planar);
    let round = m.nozzle.shape == Opening::Round;
    let line = |v: [f64; 3]| {
        format!(
            "{:?}*(x - ({:?})) + {:?}*(y - ({:?}))",
            v[0], at[0], v[1], at[1]
        )
    };
    let text = match (planar, round) {
        (true, _) => format!("{half:?} - abs(x - ({:?}))", at[0]),
        (false, true) => format!("{half:?} - hypot(x - ({:?}), y - ({:?}))", at[0], at[1]),
        (false, false) => format!(
            "min({half:?} - abs({}), {wide:?} - abs({}))",
            line(e),
            line(f)
        ),
    };
    let depth = move |x: [f64; 3]| {
        let r = [x[0] - at[0], x[1] - at[1]];
        let dot = |v: [f64; 3]| v[0] * r[0] + v[1] * r[1];
        match (planar, round) {
            (true, _) => half - r[0].abs(),
            (false, true) => half - r[0].hypot(r[1]),
            (false, false) => (half - dot(e).abs()).min(wide - dot(f).abs()),
        }
    };
    (text, depth)
}
