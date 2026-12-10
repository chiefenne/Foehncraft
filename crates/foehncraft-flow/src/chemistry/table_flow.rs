//! Flamelet tables in the cells of a flow (stage H2c): `[chemistry]
//! interaction = "table"`.
//!
//! The flow transports the mixture fraction Z and the progress variable C
//! of the table as two `[scalars]` entries; everything else is read from
//! the table ([`super::table`]) at the (Z, C) of each cell before each
//! outer iteration:
//!
//! - **C** gets the source of the table, ω̇_C/ρ per unit mass, linearised
//!   in C (S = S_u + S_p C with S_p = min(0, ∂(ω̇_C/ρ)/∂C), the slope by a
//!   difference in the table), and the table's diffusivity ρD_C, which
//!   carries the preferential diffusion of the flamelets (the flame of C
//!   alone burns at the speed of the detailed one, [`super::table::fgm_flame`]);
//! - **Z** gets λ/c_p of the table (no source);
//! - the **species** of the case follow the table's mass fractions through
//!   a stiff relaxation source κ (Y_table − Y) with κ = [`STIFF`] (the
//!   rows of the species stay as they are, and the ledger books the source
//!   as the term `reaction`: the change the table makes, which in a
//!   transported Z holds the elements of the flamelets, not those of the
//!   flow);
//! - the **temperature** is held at the table's in every cell (the held
//!   rows of the energy equation, D213: the energy ledger books the heat
//!   into them), so that the density ρ = p W/(R T) of the flow and the
//!   mixture properties follow the table.
//!
//! With a turbulence model the table is looked up at the segregations of
//! Z and c from the algebraic balance of production and dissipation of
//! their variances, φ''² = 2 (ν_t/Sc_t)(k/ε)|∇φ̃|²/C_d, C_d = 2 (the
//! variance equations of the usual FPV/FGM closures with their transport
//! dropped), S = φ''²/(φ̃(1 − φ̃)).
//!
//! - a **slow species** of `[chemistry] transported` (stage H4: NO, whose
//!   time scale is far longer than the flamelets') is carried by a scalar
//!   of its own with the table's production ω̃⁺ and destruction ω̃⁻ (per
//!   unit mass, Favre-averaged), the destruction scaled by the transported
//!   over the table's mass fraction (Ihme & Pitsch 2008, Combust. Flame
//!   155:70): S = ω̃⁺/ρ̄ + (ω̃⁻/ρ̄) Y/Ỹ_table, implicit in Y, and the
//!   diffusivity λ/c_p of Z. The table's own mass fraction of the species
//!   (the flamelets' steady value) stays among the species, for comparison.
//!
//! The stretch axis of a premixed table is read at Ka = 0 (the
//! unstretched flamelets); the Karlovitz number of the cells comes with
//! the turbulent burner stage (H5).

use super::table::{Point, Table, V_CP, V_DIFF, V_HEAT, V_LAMBDA, V_OMEGA, V_RHO, V_T, V_Y};
use anyhow::{Context, Result};
use rayon::prelude::*;

/// κ of the relaxation of the species to the table (1/s): a cell's mass
/// fractions settle to the table's within a fraction 1/(1 + κ Δt) of a
/// step, or of the convection and diffusion rates of its rows.
pub const STIFF: f64 = 1e9;

/// C_d of the algebraic variances (the ratio of the scalar to the
/// turbulence time scale, 2 in the usual closures).
pub const C_D: f64 = 2.0;

/// The turbulent Schmidt number of the variances.
pub const SC_T: f64 = 0.85;

/// A flamelet table coupled to a flow.
pub struct TableLink {
    /// The table.
    pub table: Table,
    /// The scalars of Z and C.
    z_name: String,
    c_name: String,
    /// Per transported species of the case (the closure last and not
    /// transported): the index of the table variable.
    var_of: Vec<usize>,
    /// The table's temperature and transported mass fractions of the
    /// cells at the last renewal.
    last_t: Vec<f64>,
    last_y: Vec<Vec<f64>>,
    /// The progress variable of the cells within the table's bounds at
    /// their Z (the start field: a start value above the burnt bound
    /// starts the cell burnt).
    last_c: Vec<f64>,
    /// The slow species (stage H4): the scalar, the table variables of
    /// production, destruction and mass fraction.
    slow: Vec<Slow>,
}

/// A slow species carried by a scalar of its own (stage H4).
#[derive(Debug, Clone)]
struct Slow {
    species: String,
    scalar: String,
    production: usize,
    destruction: usize,
    mass_fraction: usize,
}

/// The smallest mass fraction of the table that scales the destruction of
/// a slow species (below it the destruction rate is taken as zero: a
/// state without the species does not destroy it).
pub const SLOW_FLOOR: f64 = 1e-20;

/// What one renewal found.
#[derive(Debug, Clone, Default)]
pub struct TableUpdate {
    /// The heat release Σ q V of the table (W).
    pub heat_release: f64,
    /// Σ ω̇_C V/(C_b − C_u) (kg/s): the burning rate as a mass of fresh
    /// mixture per second.
    pub burning: f64,
    /// The production Σ ρ V S per species of the case (kg/s), the closure
    /// last (from the others).
    pub production: Vec<f64>,
    /// The table's temperature range over the cells (K).
    pub temperature: [f64; 2],
    /// Per slow species (stage H4): its name and the net source
    /// Σ ρ V S at the current fields (kg/s).
    pub slow: Vec<(String, f64)>,
}

impl TableLink {
    /// The table of `path` for the case species `names` (closure last).
    pub fn new(
        path: &str,
        z_name: String,
        c_name: String,
        names: &[String],
        transported: &std::collections::BTreeMap<String, String>,
    ) -> Result<Self> {
        let table = Table::load(std::path::Path::new(path))?;
        let var = |n: String| {
            table
                .header
                .variables
                .iter()
                .position(|v| *v == n)
                .with_context(|| format!("the table has no variable `{n}`"))
        };
        let slow = transported
            .iter()
            .map(|(sp, sc)| {
                Ok(Slow {
                    species: sp.clone(),
                    scalar: sc.clone(),
                    production: var(format!("production_{sp}"))?,
                    destruction: var(format!("destruction_{sp}"))?,
                    mass_fraction: var(format!("Y_{sp}"))?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let var_of = names[..names.len() - 1]
            .iter()
            .map(|n| {
                table
                    .header
                    .species
                    .iter()
                    .position(|s| s == n)
                    .map(|k| V_Y + k)
                    .with_context(|| format!("species `{n}` is not in the table"))
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            table,
            z_name,
            c_name,
            var_of,
            last_t: Vec::new(),
            last_y: Vec::new(),
            last_c: Vec::new(),
            slow,
        })
    }

    /// Reads the table at the (Z, C) of every cell and sets the sources,
    /// diffusivities, species and temperatures of the next outer iteration;
    /// the held temperatures and the species' targets move from the
    /// current fields towards the table's by `relax` (1: to the table; a
    /// steady run relaxes with `[chemistry] relaxation`).
    pub fn update(
        &mut self,
        fl: &mut crate::simplec::Flow,
        volume: &[f64],
        relax: f64,
    ) -> Result<TableUpdate> {
        let nc = volume.len();
        let (z, c) = {
            let sc = fl.scalars.as_ref().context("scalars")?;
            (
                sc.field_cells(fl.dev.as_mut(), &self.z_name)?,
                sc.field_cells(fl.dev.as_mut(), &self.c_name)?,
            )
        };
        let (z, c) = (&z[..nc], &c[..nc]);
        // the segregations of a turbulent flow
        let seg = match fl.turbulence.as_ref() {
            Some(tu) => {
                let (k, eps) = tu.k_and_epsilon(fl.dev.as_mut())?;
                let nut = fl.dev.download(tu.nu_t_buf())?;
                let gz = gradient(&fl.disc, z);
                let gc = gradient(&fl.disc, c);
                Some((k, eps, nut, gz, gc))
            }
            None => None,
        };
        let bad = |v: &[f64]| v.iter().filter(|x| !x.is_finite()).count();
        anyhow::ensure!(
            bad(z) + bad(c) == 0,
            "the table's scalars are not finite in {} cells (`{}`) and {} cells (`{}`)",
            bad(z),
            self.z_name,
            bad(c),
            self.c_name
        );
        if let Some((k, eps, nut, gz, gc)) = &seg {
            let g = |v: &[[f64; 3]]| {
                v.iter()
                    .filter(|x| !x.iter().all(|a| a.is_finite()))
                    .count()
            };
            anyhow::ensure!(
                bad(k) + bad(eps) + bad(nut) + g(gz) + g(gc) == 0,
                "the turbulence of the table's segregations is not finite: k {}, ε {}, ν_t {}, ∇Z {}, ∇C {} cells",
                bad(k),
                bad(eps),
                bad(nut),
                g(gz),
                g(gc)
            );
        }
        let tab = &self.table;
        let nvar = tab.nvar();
        // per cell: the table's values and the slope of ω̇_C/ρ in C
        let cells: Vec<(Vec<f64>, f64, f64, f64)> = (0..nc)
            .into_par_iter()
            .map(|i| {
                let (sz, sc) = match &seg {
                    Some((k, eps, nut, gz, gc)) => {
                        // a cell without turbulence (ε at its floor, ν_t
                        // zero) has no segregation
                        let tau = if eps[i] > 0.0 {
                            k[i].max(0.0) / eps[i]
                        } else {
                            0.0
                        };
                        let var = |g: &[f64; 3]| {
                            let v = 2.0
                                * (nut[i].max(0.0) / SC_T)
                                * tau
                                * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2])
                                / C_D;
                            if v.is_finite() { v } else { 0.0 }
                        };
                        let zm = z[i].clamp(0.0, 1.0);
                        let sz = if zm > 0.0 && zm < 1.0 {
                            (var(&gz[i]) / (zm * (1.0 - zm))).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        let p0 = Point {
                            z: zm,
                            sz,
                            ..Point::default()
                        };
                        let (_, cu, cb) = tab.normalised(&p0);
                        let d = (cb - cu).max(1e-12);
                        let cn = ((c[i] - cu) / d).clamp(0.0, 1.0);
                        let sc = if cn > 0.0 && cn < 1.0 {
                            (var(&gc[i]) / (d * d) / (cn * (1.0 - cn))).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        (sz, sc)
                    }
                    None => (0.0, 0.0),
                };
                let p = Point {
                    z: z[i].clamp(0.0, 1.0),
                    sz,
                    c: c[i],
                    sc,
                    ka: 0.0,
                };
                let mut out = vec![0.0; nvar];
                tab.lookup(&p, &mut out);
                let (_, cu, cb) = tab.normalised(&p);
                let d = (cb - cu).max(1e-12);
                // the slope of ω̇_C/ρ in C, one-sided away from the bounds
                let h = 1e-3 * d;
                let mut o2 = vec![0.0; nvar];
                let up = c[i] + h <= cb;
                tab.lookup(
                    &Point {
                        c: if up { c[i] + h } else { c[i] - h },
                        ..p
                    },
                    &mut o2,
                );
                let r1 = out[V_OMEGA] / out[V_RHO];
                let r2 = o2[V_OMEGA] / o2[V_RHO];
                let slope = if up { (r2 - r1) / h } else { (r1 - r2) / h };
                (out, slope, cu, d)
            })
            .collect();
        // the progress variable: source and diffusivity
        let mut su = vec![0.0; nc];
        let mut sp = vec![0.0; nc];
        let mut upd = TableUpdate {
            temperature: [f64::INFINITY, f64::NEG_INFINITY],
            ..TableUpdate::default()
        };
        let mut burning = Vec::with_capacity(nc);
        let mut heat = Vec::with_capacity(nc);
        for (i, (out, slope, cu, d)) in cells.iter().enumerate() {
            let r = out[V_OMEGA] / out[V_RHO];
            let cb = cu + d;
            if c[i] >= cb {
                // at and above the burnt bound of its Z the cell may not
                // make more C: the burnt flamelet's rate only if it is a
                // sink, and a stiff sink back to the bound (the table
                // holds its values there, and a positive rate of the
                // burnt end would let C run away where the flow leaves it)
                sp[i] = -STIFF;
                su[i] = r.min(0.0) + STIFF * cb;
            } else {
                let p = slope.min(0.0);
                sp[i] = p;
                su[i] = r - p * c[i];
            }
            // a cell held at the burnt bound makes no C and books no heat
            let on = if c[i] >= cb { 0.0 } else { 1.0 };
            burning.push(on * out[V_OMEGA] * volume[i] / d);
            heat.push(on * out[V_HEAT] * volume[i]);
            upd.temperature[0] = upd.temperature[0].min(out[V_T]);
            upd.temperature[1] = upd.temperature[1].max(out[V_T]);
        }
        use foehncraft_core::exact::ExactSumIter as _;
        upd.burning = burning.iter().exact_sum();
        upd.heat_release = heat.iter().exact_sum();
        let disc = &fl.disc;
        let face = |cell: &dyn Fn(usize) -> f64| -> Vec<f64> {
            (0..disc.n_faces)
                .map(|f| {
                    let o = disc.owner[f] as usize;
                    if f < disc.n_interior {
                        let n = disc.neighbour[f] as usize;
                        let w = disc.weight[f];
                        let (a, b) = (cell(o), if n < nc { cell(n) } else { cell(o) });
                        w * a + (1.0 - w) * b
                    } else {
                        cell(o)
                    }
                })
                .collect()
        };
        let g_c = face(&|i| cells[i].0[V_DIFF]);
        let g_z = face(&|i| cells[i].0[V_LAMBDA] / cells[i].0[V_CP]);
        // the species: relaxed to the table
        let ns = self.var_of.len();
        let mut ysu = vec![vec![0.0; nc]; ns];
        let ysp = vec![vec![-STIFF; nc]; ns];
        let mut prod = vec![0.0; ns + 1];
        let y = fl
            .scalars
            .as_ref()
            .and_then(|s| s.species())
            .map(|l| l.y_cell.clone())
            .context("species")?;
        self.last_y = vec![vec![0.0; nc]; ns];
        for (k, &v) in self.var_of.iter().enumerate() {
            let mut acc = Vec::with_capacity(nc);
            for i in 0..nc {
                let yt = y[k][i] + relax * (cells[i].0[v] - y[k][i]);
                self.last_y[k][i] = yt;
                ysu[k][i] = STIFF * yt;
                acc.push(fl.phys.rho_at(i) * volume[i] * STIFF * (yt - y[k][i]));
            }
            prod[k] = acc.iter().exact_sum();
        }
        prod[ns] = -prod[..ns].iter().exact_sum();
        upd.production = prod;
        let t_now = if relax < 1.0 {
            let sc = fl.scalars.as_ref().context("scalars")?;
            sc.energy_temperature(fl.dev.as_mut())?
        } else {
            Vec::new()
        };
        self.last_t = cells
            .iter()
            .enumerate()
            .map(|(i, x)| match t_now.get(i) {
                Some(&t) => t + relax * (x.0[V_T] - t),
                None => x.0[V_T],
            })
            .collect();
        self.last_c = cells
            .iter()
            .zip(c)
            .map(|((_, _, cu, d), &ci)| ci.clamp(*cu, cu + d))
            .collect();
        // the slow species: production plus the destruction scaled by the
        // transported over the table's mass fraction, implicit in Y
        let mut slow_sources = Vec::with_capacity(self.slow.len());
        for s in &self.slow {
            let yt = {
                let sc = fl.scalars.as_ref().context("scalars")?;
                sc.field_cells(fl.dev.as_mut(), &s.scalar)?
            };
            let mut su = vec![0.0; nc];
            let mut sp = vec![0.0; nc];
            let mut net = Vec::with_capacity(nc);
            for i in 0..nc {
                let out = &cells[i].0;
                let r = out[V_RHO];
                su[i] = out[s.production] / r;
                let y_tab = out[s.mass_fraction];
                sp[i] = if y_tab > SLOW_FLOOR {
                    (out[s.destruction] / r / y_tab).min(0.0)
                } else {
                    0.0
                };
                net.push(fl.phys.rho_at(i) * volume[i] * (su[i] + sp[i] * yt[i]));
            }
            upd.slow.push((s.species.clone(), net.iter().exact_sum()));
            slow_sources.push((s.scalar.clone(), su, sp));
        }
        let t: Vec<Option<f64>> = self.last_t.iter().map(|&x| Some(x)).collect();
        let dev = fl.dev.as_mut();
        let sc = fl.scalars.as_mut().context("scalars")?;
        let mut conservative = vec![self.z_name.clone(), self.c_name.clone()];
        conservative.extend(self.slow.iter().map(|s| s.scalar.clone()));
        sc.set_conservative(conservative);
        for (name, su, sp) in slow_sources {
            sc.set_field_reaction(dev, &name, su, Some(sp))?;
            sc.set_field_gamma(dev, &name, &g_z)?;
        }
        sc.set_unrelaxed_species(true);
        sc.set_field_reaction(dev, &self.c_name, su, Some(sp))?;
        sc.set_field_gamma(dev, &self.c_name, &g_c)?;
        sc.set_field_gamma(dev, &self.z_name, &g_z)?;
        sc.set_reaction_with(dev, ysu, Some(ysp), vec![0.0; nc])?;
        sc.set_energy_frozen(dev, Some(&t))?;
        Ok(upd)
    }
}

impl TableLink {
    /// Puts the table's temperature and mass fractions of the last
    /// renewal into the fields themselves and refreshes the density: the
    /// start fields of a run, so that its first step does not begin with
    /// the jump from the case's start fields to the table.
    pub fn impose(&self, fl: &mut crate::simplec::Flow) -> Result<()> {
        let dev = fl.dev.as_mut();
        let sc = fl.scalars.as_mut().context("scalars")?;
        sc.set_energy_temperature(dev, &self.last_t)?;
        sc.set_species_cells(dev, &self.last_y)?;
        sc.set_field_cells(dev, &self.c_name, &self.last_c)?;
        fl.refresh_density()
    }
}

/// The Green–Gauss gradient per cell of a cell field (faces linearly
/// interpolated, boundary faces at the cell value).
fn gradient(d: &foehncraft_fv::disc::Discretisation, phi: &[f64]) -> Vec<[f64; 3]> {
    let nc = phi.len();
    let mut g = vec![[0.0; 3]; nc];
    for f in 0..d.n_faces {
        let o = d.owner[f] as usize;
        let s = [d.face_area.x[f], d.face_area.y[f], d.face_area.z[f]];
        let v = if f < d.n_interior {
            let n = d.neighbour[f] as usize;
            if n >= nc {
                phi[o]
            } else {
                d.weight[f] * phi[o] + (1.0 - d.weight[f]) * phi[n]
            }
        } else {
            phi[o]
        };
        for a in 0..3 {
            g[o][a] += v * s[a];
        }
        if f < d.n_interior {
            let n = d.neighbour[f] as usize;
            if n < nc {
                for a in 0..3 {
                    g[n][a] -= v * s[a];
                }
            }
        }
    }
    for (i, gi) in g.iter_mut().enumerate() {
        let v = d.cell_volume[i];
        for x in gi.iter_mut() {
            *x /= v;
        }
    }
    g
}
