//! The particle files and the monitor table.

#[cfg(feature = "hdf5")]
use crate::solve::Frame;
use crate::solve::Monitor;
use std::fmt::Write;

/// Format name of the particle files.
pub const FORMAT: &str = "foehncraft.particles";

/// Writes a frame as a VTKHDF `PolyData` file of points
/// (`sph/particles_<step>.vtkhdf`). `volume` is the volume at rest of every
/// particle when the frame has none of its own, `densities` the reference
/// densities of the fluids (see [`crate::case::Case::materials`]). A frame of
/// several fluids also gets the field `fluid`: the number of the fluid, and
/// the number of fluids at wall particles; one of a case with nozzles the
/// field `nozzle`: the number of the nozzle that the particle is still in,
/// from 1 on, or 0; one with a viscosity law the fields `viscosity` and
/// `shear_rate` of the last step; one with `[energy]` the field
/// `temperature` (K). A frame with the fields of [`crate::detail`] gets
/// `region` and, with the walls, `wetted` and `wall_pressure`.
#[cfg(feature = "hdf5")]
pub fn write_particles(
    path: &std::path::Path,
    case: &str,
    f: &Frame,
    spacing: f64,
    smoothing_length: f64,
    volume: f64,
    densities: &[f64],
) -> Result<(), String> {
    use foehncraft_mesh::vtkhdf::{Attr, PointField, write_points};
    let flat: Vec<f64> = f.v.iter().flatten().copied().collect();
    let rest = |i: usize| {
        let k = f.fluid.get(i).map_or(0, |k| usize::from(*k));
        densities.get(k).copied().unwrap_or(densities[0])
    };
    let vol: Vec<f64> = (f.rho.iter().enumerate())
        .map(|(i, r)| f.volume.get(i).unwrap_or(&volume) * rest(i) / r)
        .collect();
    let fluid: Vec<f64> = f.fluid.iter().map(|&k| f64::from(k)).collect();
    let kind: Vec<f64> = (0..f.x.len())
        .map(|i| f64::from(u8::from(i >= f.liquid)))
        .collect();
    let body: Vec<f64> = f.wall.iter().map(|&w| f64::from(w)).collect();
    let id: Vec<f64> = f.id.iter().map(|&w| f64::from(w)).collect();
    let surface: Vec<f64> = f.surface.iter().map(|&s| f64::from(u8::from(s))).collect();
    let one = |name, values| PointField {
        name,
        values,
        components: 1,
    };
    let mut fields = vec![
        PointField {
            name: "velocity",
            values: &flat,
            components: 3,
        },
        one("pressure", &f.p),
        one("density", &f.rho),
        one("volume", &vol),
        one("kind", &kind),
        one("body", &body),
        one("surface", &surface),
        one("particle_id", &id),
    ];
    if !fluid.is_empty() {
        fields.push(one("fluid", &fluid));
    }
    if let Some(d) = &f.fields {
        // (the wetted walls and the empty spaces, `crate::detail`)
        for (name, values) in [
            ("wetted", &d.wetted),
            ("wall_pressure", &d.wall_pressure),
            ("region", &d.region),
        ] {
            if values.len() == f.x.len() {
                fields.push(one(name, values));
            }
        }
    }
    let nozzle: Vec<f64> = f.nozzle.iter().map(|&k| f64::from(k)).collect();
    if !nozzle.is_empty() {
        fields.push(one("nozzle", &nozzle));
    }
    if !f.viscosity.is_empty() {
        fields.push(one("viscosity", &f.viscosity));
        fields.push(one("shear_rate", &f.shear_rate));
    }
    if !f.temperature.is_empty() {
        fields.push(one("temperature", &f.temperature));
    }
    let attrs = [
        ("format", Attr::Str(FORMAT)),
        ("format_version", Attr::U64(1)),
        ("case", Attr::Str(case)),
        ("step", Attr::U64(f.step as u64)),
        ("time", Attr::F64(f.time)),
        ("spacing", Attr::F64(spacing)),
        ("smoothing_length", Attr::F64(smoothing_length)),
        ("liquid", Attr::U64(f.liquid as u64)),
    ];
    write_points(path, &f.x, &fields, &attrs).map_err(|e| format!("{e:#}"))
}

/// The header of `sph.csv`; `nozzles`: the case has some, `energy`: it has a
/// temperature, `slides`: a wall has a slip law.
pub fn csv_header(walls: &[String], nozzles: bool, energy: bool, slides: bool) -> String {
    let mut s = String::from(
        "step,time,dt,particles,kinetic_energy,potential_energy,max_speed,x_min,x_max,y_min,y_max,z_min,z_max",
    );
    for w in walls {
        for k in ["fx", "fy", "fz", "tx", "ty", "tz"] {
            let _ = write!(s, ",{w}_{k}");
        }
    }
    if nozzles {
        s.push_str(",poured,asked,left");
    }
    if energy {
        s.push_str(",temperature_min,temperature_mean,temperature_max");
        for w in walls {
            let _ = write!(s, ",{w}_heat");
        }
        s.push_str(",surface_heat,friction_heat");
    }
    if slides {
        for w in walls {
            for k in [
                "wetted",
                "slip_speed",
                "friction_fx",
                "friction_fy",
                "friction_fz",
                "friction_tx",
                "friction_ty",
                "friction_tz",
                "friction_power",
                "slip_heat",
            ] {
                let _ = write!(s, ",{w}_{k}");
            }
        }
        s.push_str(",viscous_heat");
    }
    s
}

/// A row of `sph.csv`.
pub fn csv_row(m: &Monitor) -> String {
    let mut s = format!(
        "{},{:.9e},{:.6e},{},{:.9e},{:.9e},{:.6e}",
        m.step, m.time, m.dt, m.particles, m.kinetic, m.potential, m.max_speed
    );
    for d in 0..3 {
        let _ = write!(s, ",{:.9e},{:.9e}", m.lower[d], m.upper[d]);
    }
    for l in &m.loads {
        for v in l.force.iter().chain(&l.torque) {
            let _ = write!(s, ",{v:.9e}");
        }
    }
    if let Some(p) = &m.poured {
        let _ = write!(s, ",{:.9e},{:.9e},{:.9e}", p.poured, p.asked, p.left);
    }
    if let Some(w) = &m.warmth {
        let more = [w.surface, w.friction];
        for v in w.temperature.iter().chain(&w.walls).chain(&more) {
            let _ = write!(s, ",{v:.9e}");
        }
    }
    if let Some(k) = &m.slides {
        for w in &k.walls {
            let (first, last) = ([w.wetted, w.speed], [w.power, w.heat]);
            for v in first.iter().chain(&w.force).chain(&w.torque).chain(&last) {
                let _ = write!(s, ",{v:.9e}");
            }
        }
        let _ = write!(s, ",{:.9e}", k.viscous);
    }
    s
}
