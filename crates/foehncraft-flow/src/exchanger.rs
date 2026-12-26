//! The numbers of a heat exchanger (D194 §9c.3, stage MF-D):
//! `[[output.exchangers]]` names a hot and a cold fluid region of a
//! conjugate case, and the report, `result.json` and the log columns
//! `exchanger.<name>.<quantity>` give its duty, effectiveness, NTU and UA.
//!
//! A stream is the fluid part (or the parts) its region belongs to: all
//! fluid cells connected with it. With ṁ_in, ṁ_out the mass flows through
//! the open boundaries of the stream and h, T the values the energy
//! equation convects there,
//!
//!   T_in = Σ ṁ T / Σ ṁ over the inflow faces (likewise T_out),
//!   H = Σ_in ṁ h − Σ_out ṁ h,   Q_hot = H + q,   Q_cold = −(H + q),
//!   C = H/(T_in − T_out)   (the capacity rate ṁ c̄_p),
//!   Q = (Q_hot + Q_cold)/2,   ε = Q/(C_min (T_hot,in − T_cold,in)),
//!   UA = Q/ΔT_lm,   NTU = UA/C_min.
//!
//! with q the heat conducted in through the open boundaries (next to
//! nothing but for a slow stream with a fixed inlet temperature).
//!
//! ΔT_lm is the log-mean of the temperature differences at the two ends, in
//! counterflow or in parallel flow (`arrangement`). A cross-flow exchanger
//! takes the counterflow ΔT_lm, so its UA contains the correction factor F
//! (Incropera et al., *Fundamentals of Heat and Mass Transfer*, ch. 11).
//! The heat a stream exchanges with anything else (an outer wall, viscous
//! heating) is the difference of Q_hot and Q_cold.

use crate::case::FlowCase;
use crate::console::{Frame, sci};
use crate::diag;
use crate::materials::RegionKind;
use anyhow::Result;
use foehncraft_mesh::Mesh;
use serde::{Deserialize, Serialize};

/// How the two streams of an exchanger run.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, schemars::JsonSchema,
)]
#[serde(rename_all = "kebab-case")]
pub enum Arrangement {
    /// Opposite directions (default); also for cross flow, where UA then
    /// contains the correction factor F.
    #[default]
    Counterflow,
    /// The same direction.
    Parallel,
}

/// `[[output.exchangers]]`: the duty and effectiveness between two streams
/// (D194).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExchangerSection {
    /// Name (report, log columns `exchanger.<name>.<quantity>`); default
    /// `<hot>-<cold>`.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub name: String,
    /// A fluid region of the stream that gives the heat.
    pub hot: String,
    /// A fluid region of the stream that takes it.
    pub cold: String,
    /// `counterflow` (default, also for cross flow) or `parallel`: the ends
    /// whose temperature differences the log-mean takes.
    #[serde(default)]
    pub arrangement: Arrangement,
}

impl ExchangerSection {
    /// The name, `<hot>-<cold>` when none is given.
    pub fn label(&self) -> String {
        if self.name.is_empty() {
            format!("{}-{}", self.hot, self.cold)
        } else {
            self.name.clone()
        }
    }
}

/// What one stream carries through its open boundaries: Σ ṁ (kg/s), Σ ṁ h
/// (W) and Σ ṁ T (kg K/s) of the boundaries it enters and of those it
/// leaves by.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct StreamFlow {
    /// The boundaries with a net flow into the domain.
    pub inflow: [f64; 3],
    /// The boundaries with a net flow out of it.
    pub outflow: [f64; 3],
    /// The heat (W) that conduction brings in through these faces (a fixed
    /// inlet temperature passes some against a slow stream).
    pub conduction: f64,
}

impl StreamFlow {
    /// Adds a boundary: the net Σ ṁ, Σ ṁ h and Σ ṁ T out of the domain and
    /// the heat conducted in. A boundary is an inlet or an outlet as a
    /// whole: what a vortex carries back in through an outlet lowers the
    /// flow that leaves and is no second inlet.
    pub fn add(&mut self, net: [f64; 3], q: f64) {
        self.conduction += q;
        let (side, sign) = if net[0] < 0.0 {
            (&mut self.inflow, -1.0)
        } else {
            (&mut self.outflow, 1.0)
        };
        for (s, n) in side.iter_mut().zip(net) {
            *s += sign * n;
        }
    }

    fn join(&mut self, o: &Self) {
        self.conduction += o.conduction;
        for i in 0..3 {
            self.inflow[i] += o.inflow[i];
            self.outflow[i] += o.outflow[i];
        }
    }
}

/// One stream of an exchanger.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct Stream {
    /// The region.
    pub region: String,
    /// The mass flow into the domain (kg/s).
    pub mass_flow: f64,
    /// The mass-flow weighted temperature of the inflow (K).
    pub inlet_temperature: f64,
    /// The mass-flow weighted temperature of the outflow (K), net of what
    /// flows back in at an outlet.
    pub outlet_temperature: f64,
    /// ṁ c̄_p (W/K), c̄_p the mean between inlet and outlet.
    pub capacity_rate: f64,
    /// The heat the stream gives (hot) or takes (cold), W.
    pub heat: f64,
}

/// The numbers of one exchanger.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct Exchanger {
    /// Name.
    pub name: String,
    /// The two streams.
    pub hot: Stream,
    /// See `hot`.
    pub cold: Stream,
    /// Q (W): the mean of the heat the hot stream gives and the cold one
    /// takes.
    pub duty: f64,
    /// Q_hot − Q_cold (W): what goes elsewhere (or into storage).
    pub unbalanced: f64,
    /// ε = Q/(C_min (T_hot,in − T_cold,in)).
    pub effectiveness: f64,
    /// C_min/C_max.
    pub capacity_ratio: f64,
    /// ΔT_lm (K); NaN (`null`) where the two ends have no common sign.
    pub log_mean_temperature_difference: f64,
    /// UA = Q/ΔT_lm (W/K).
    pub ua: f64,
    /// NTU = UA/C_min.
    pub ntu: f64,
}

/// The log-mean of two temperature differences; NaN unless both have one
/// sign.
pub fn log_mean(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 || !(a * b).is_finite() {
        return f64::NAN;
    }
    let x = (a / b).ln();
    // (a − b)/ln(a/b) → the arithmetic mean at a = b
    if x.abs() < 1e-6 {
        0.5 * (a + b)
    } else {
        (a - b) / x
    }
}

impl Stream {
    fn of(region: &str, f: &StreamFlow, hot: bool) -> Self {
        let mean = |s: &[f64; 3]| if s[0] > 0.0 { s[2] / s[0] } else { f64::NAN };
        let (ti, to) = (mean(&f.inflow), mean(&f.outflow));
        let convected = f.inflow[1] - f.outflow[1];
        let given = convected + f.conduction;
        Self {
            region: region.to_string(),
            mass_flow: f.inflow[0],
            inlet_temperature: ti,
            outlet_temperature: to,
            capacity_rate: convected / (ti - to),
            heat: if hot { given } else { -given },
        }
    }
}

impl Exchanger {
    fn of(s: &ExchangerSection, hot: &StreamFlow, cold: &StreamFlow) -> Self {
        let (h, c) = (
            Stream::of(&s.hot, hot, true),
            Stream::of(&s.cold, cold, false),
        );
        let duty = 0.5 * (h.heat + c.heat);
        let (lo, hi) = (
            h.capacity_rate.min(c.capacity_rate),
            h.capacity_rate.max(c.capacity_rate),
        );
        let ends = match s.arrangement {
            Arrangement::Counterflow => (
                h.inlet_temperature - c.outlet_temperature,
                h.outlet_temperature - c.inlet_temperature,
            ),
            Arrangement::Parallel => (
                h.inlet_temperature - c.inlet_temperature,
                h.outlet_temperature - c.outlet_temperature,
            ),
        };
        let lm = log_mean(ends.0, ends.1);
        let ua = duty / lm;
        Self {
            name: s.label(),
            duty,
            unbalanced: h.heat - c.heat,
            effectiveness: duty / (lo * (h.inlet_temperature - c.inlet_temperature)),
            capacity_ratio: lo / hi,
            log_mean_temperature_difference: lm,
            ua,
            ntu: ua / lo,
            hot: h,
            cold: c,
        }
    }
}

/// Checks `[[output.exchangers]]` (EXC001).
pub fn validate(case: &FlowCase) -> Result<()> {
    let mut seen: Vec<String> = Vec::new();
    for s in &case.output.exchangers {
        let name = s.label();
        let at = format!("[[output.exchangers]] `{name}`");
        crate::need!(
            !seen.contains(&name),
            EXCHANGER,
            "{at}: the name is used twice"
        );
        for r in [&s.hot, &s.cold] {
            crate::need!(
                case.regions
                    .get(r)
                    .is_some_and(|x| x.kind == RegionKind::Fluid),
                EXCHANGER,
                "{at}: `{r}` is not a fluid region of the case; hot and cold name fluid regions \
                 of [regions]"
            );
        }
        crate::need!(
            s.hot != s.cold,
            EXCHANGER,
            "{at}: hot and cold are the same region"
        );
        crate::need!(
            crate::cht::is_cht(case),
            EXCHANGER,
            "{at} needs a conjugate case: the energy equation ([energy]) and a solid region or a \
             thin wall between the two fluids"
        );
        seen.push(name);
    }
    Ok(())
}

/// The exchangers of a run: the fluid parts of their streams.
#[derive(Debug, Clone)]
pub struct Exchangers {
    sections: Vec<ExchangerSection>,
    /// Per exchanger the parts of the hot and of the cold stream.
    parts: Vec<[Vec<usize>; 2]>,
}

impl Exchangers {
    /// The exchangers of `case` on its flow mesh `mesh`; the energy equation
    /// of `fl` then sums what each fluid part carries. `None` without
    /// `[[output.exchangers]]`.
    pub fn new(
        fl: &mut crate::simplec::Flow,
        case: &FlowCase,
        mesh: &Mesh,
    ) -> Result<Option<Self>> {
        if case.output.exchangers.is_empty() {
            return Ok(None);
        }
        let Some(view) = fl.cht.as_deref().map(|c| c.view.clone()) else {
            return Ok(None);
        };
        let p = crate::fluids::parts(mesh);
        let of_region = |r: &str| -> Vec<usize> {
            let zones = &case.regions[r].zones;
            let mut v: Vec<usize> = (0..mesh.n_cells)
                .filter(|&c| zones.contains(&mesh.zones[mesh.cell_zone[c] as usize]))
                .map(|c| p.part[c] as usize)
                .collect();
            v.sort_unstable();
            v.dedup();
            v
        };
        let mut open = vec![false; p.n];
        for b in &mesh.boundaries {
            if (case.boundary.get(&b.name)).is_some_and(crate::bc::BoundaryCondition::is_open) {
                for f in b.range() {
                    open[p.part[mesh.owner[f] as usize] as usize] = true;
                }
            }
        }
        let mut parts = Vec::new();
        for s in &case.output.exchangers {
            let pair = [of_region(&s.hot), of_region(&s.cold)];
            for (r, v) in [&s.hot, &s.cold].iter().zip(&pair) {
                crate::need!(
                    v.iter().any(|&k| open[k]),
                    EXCHANGER,
                    "[[output.exchangers]] `{}`: the stream of region `{r}` has no inlet or \
                     outlet; duty and effectiveness are those of streams that enter and leave",
                    s.label()
                );
            }
            crate::need!(
                !pair[0].iter().any(|k| pair[1].contains(k)),
                EXCHANGER,
                "[[output.exchangers]] `{}`: regions `{}` and `{}` are connected: one stream, \
                 not two",
                s.label(),
                s.hot,
                s.cold
            );
            parts.push(pair);
        }
        // per boundary face of the full mesh the part of its cell
        let mut of_cell = vec![u32::MAX; view.mesh.n_cells];
        for (c, &g) in view.cell.iter().enumerate() {
            of_cell[g as usize] = p.part[c];
        }
        let ni = view.mesh.n_interior_faces();
        let faces: Vec<u32> = (view.mesh.owner[ni..].iter())
            .map(|&o| of_cell[o as usize])
            .collect();
        if let Some((sc, _)) = crate::cht::energy_fields(fl) {
            sc.set_energy_streams(faces, p.n);
        }
        Ok(Some(Self {
            sections: case.output.exchangers.clone(),
            parts,
        }))
    }

    /// The numbers from the summaries of the scalars.
    pub fn values(&self, scalars: &[crate::scalar::ScalarSummary]) -> Vec<Exchanger> {
        let Some(e) = scalars.iter().find_map(|s| s.energy.as_ref()) else {
            return Vec::new();
        };
        if e.streams.is_empty() {
            return Vec::new();
        }
        let sum = |v: &[usize]| {
            let mut s = StreamFlow::default();
            for &k in v {
                s.join(&e.streams[k]);
            }
            s
        };
        (self.sections.iter().zip(&self.parts))
            .map(|(s, [h, c])| Exchanger::of(s, &sum(h), &sum(c)))
            .collect()
    }
}

/// EXC002: the exchangers of a steady run whose two streams differ by more
/// than 2 % of the duty.
pub fn unbalanced(v: &[Exchanger]) -> Vec<diag::Diagnostic> {
    (v.iter()
        .filter(|x| x.unbalanced.abs() > 0.02 * x.duty.abs()))
    .map(|x| {
        diag::Diagnostic::new(
            diag::EXCHANGER_BALANCE,
            format!(
                "exchanger `{}`: the hot stream gives {} W, the cold one takes {} W",
                x.name,
                sci(x.hot.heat, 4),
                sci(x.cold.heat, 4)
            ),
        )
    })
    .collect()
}

/// The report at the end of a run.
pub fn frame(v: &[Exchanger]) -> Frame {
    let mut f = Frame::new("Heat exchangers").summary();
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            f.push_rule();
        }
        f.push_text(format!("Exchanger {}", x.name));
        for (what, s) in [("hot", &x.hot), ("cold", &x.cold)] {
            f.push_kv(
                &format!("  Stream {} ({what})", s.region),
                format!(
                    "{:.3} -> {:.3} K, {} kg/s, C = {} W/K",
                    s.inlet_temperature,
                    s.outlet_temperature,
                    sci(s.mass_flow, 4),
                    sci(s.capacity_rate, 4)
                ),
            );
        }
        f.push_kv(
            "  Duty",
            format!(
                "{} W  (hot - cold {} W)",
                sci(x.duty, 5),
                sci(x.unbalanced, 2)
            ),
        );
        f.push_kv(
            "  Effectiveness",
            format!(
                "{:.4}  (C_min/C_max = {:.4})",
                x.effectiveness, x.capacity_ratio
            ),
        );
        f.push_kv(
            "  NTU, UA",
            format!(
                "{:.4}, {} W/K  (log-mean difference {:.3} K)",
                x.ntu,
                sci(x.ua, 4),
                x.log_mean_temperature_difference
            ),
        );
    }
    f
}

#[cfg(test)]
mod tests {
    use super::*;

    fn section(arrangement: Arrangement) -> ExchangerSection {
        ExchangerSection {
            name: String::new(),
            hot: "oil".into(),
            cold: "water".into(),
            arrangement,
        }
    }

    /// A stream of ṁ c_p = `c` (c_p = 1000) from `a` to `b`.
    fn stream(c: f64, a: f64, b: f64) -> StreamFlow {
        let mut s = StreamFlow::default();
        let m = c / 1000.0;
        s.add([-m, -c * (a - 298.15), -m * a], 0.0);
        s.add([m, c * (b - 298.15), m * b], 0.0);
        s
    }

    /// Counterflow with C_r = 1/2 and NTU = 2: ε = (1 − e^−1)/(1 − e^−1/2).
    #[test]
    fn counterflow_effectiveness_gives_back_ntu() {
        let e = (1.0 - (-1.0f64).exp()) / (1.0 - 0.5 * (-1.0f64).exp());
        let q = e * 10.0 * 50.0;
        let (hot, cold) = (
            stream(10.0, 350.0, 350.0 - q / 10.0),
            stream(20.0, 300.0, 300.0 + q / 20.0),
        );
        let x = Exchanger::of(&section(Arrangement::Counterflow), &hot, &cold);
        assert!((x.duty / q - 1.0).abs() < 1e-12);
        assert!(x.unbalanced.abs() < 1e-9 * q);
        assert!((x.effectiveness - e).abs() < 1e-12);
        assert!((x.ntu - 2.0).abs() < 1e-10, "{}", x.ntu);
        assert!((x.capacity_ratio - 0.5).abs() < 1e-12);
        assert_eq!(x.name, "oil-water");
    }

    /// Parallel flow with C_r = 1 and NTU = 1: ε = (1 − e^−2)/2.
    #[test]
    fn parallel_effectiveness_gives_back_ntu() {
        let e = 0.5 * (1.0 - (-2.0f64).exp());
        let q = e * 10.0 * 50.0;
        let x = Exchanger::of(
            &section(Arrangement::Parallel),
            &stream(10.0, 350.0, 350.0 - q / 10.0),
            &stream(10.0, 300.0, 300.0 + q / 10.0),
        );
        assert!((x.ntu - 1.0).abs() < 1e-10, "{}", x.ntu);
    }

    /// Air that a vortex carries back in through the outlet changes neither
    /// the inlet temperature nor the capacity rate.
    #[test]
    fn backflow_at_an_outlet_is_no_inlet() {
        let (m, cp, t) = (0.01, 1000.0, [300.0, 320.0]);
        let mut s = StreamFlow::default();
        s.add([-m, -m * cp * t[0], -m * t[0]], 0.0);
        // 1.2 m leaves at 320 K, 0.2 m comes back at 325 K
        let out = [(1.2 * m, t[1]), (-0.2 * m, 325.0)];
        let sum = |f: &dyn Fn(f64, f64) -> f64| out.iter().map(|&(m, t)| f(m, t)).sum::<f64>();
        s.add(
            [sum(&|m, _| m), sum(&|m, t| m * cp * t), sum(&|m, t| m * t)],
            0.0,
        );
        let x = Stream::of("air", &s, false);
        assert!((x.mass_flow - m).abs() < 1e-15);
        assert_eq!(x.inlet_temperature, 300.0);
        assert!((x.outlet_temperature - 319.0).abs() < 1e-9);
        assert!((x.capacity_rate - m * cp).abs() < 1e-9);
        assert!((x.heat - 190.0).abs() < 1e-9);
    }

    /// EXC002 where 5 % of the heat of the hot stream does not arrive.
    #[test]
    fn a_loss_is_reported() {
        let x = |cold: f64| {
            Exchanger::of(
                &section(Arrangement::Counterflow),
                &stream(10.0, 350.0, 330.0),
                &stream(10.0, 300.0, cold),
            )
        };
        assert!(unbalanced(&[x(320.0)]).is_empty());
        let w = unbalanced(&[x(319.0)]);
        assert_eq!(w[0].code, "EXC002");
        assert!(w[0].message.contains("2.0000E+02"), "{}", w[0].message);
    }

    #[test]
    fn log_mean_of_equal_and_crossing_ends() {
        assert_eq!(log_mean(10.0, 10.0), 10.0);
        assert!((log_mean(20.0, 10.0) - 10.0 / 2f64.ln()).abs() < 1e-12);
        assert!(log_mean(5.0, -1.0).is_nan());
    }
}
