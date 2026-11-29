//! Line lists in the 160-character format of HITRAN and HITEMP (Rothman et
//! al., *The HITRAN 2004 molecular spectroscopic database*, JQSRT 96 (2005)
//! 139–204, table 1), the partition sums, and the temperature scaling of the
//! line intensity.
//!
//! The databases are free with registration at hitran.org; they are not
//! part of the repository (D201, `docs/verification/DATA_SOURCES.md`). The
//! reader takes the plain `.par` files (decompress the `.bz2` archives
//! first) and ends a broken record in an error that names the file and the
//! line, never a panic (D202).

use anyhow::{Result, bail};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

/// Second radiation constant `hc/k` (cm K), CODATA 2018.
pub const C2: f64 = 1.438_776_877;
/// Reference temperature of the line intensities (K).
pub const T_REF: f64 = 296.0;

/// One transition. The intensity is per molecule of the isotopologue's
/// natural abundance (HITRAN convention), at 296 K.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line {
    /// HITRAN molecule number (1 H₂O, 2 CO₂, 5 CO, …).
    pub molecule: u8,
    /// Isotopologue number within the molecule (1, 2, …; the character
    /// '0' of the file is 10, 'A' 11, 'B' 12).
    pub isotopologue: u8,
    /// Vacuum wavenumber (cm⁻¹).
    pub nu: f64,
    /// Intensity at 296 K (cm⁻¹/(molecule cm⁻²)).
    pub s: f64,
    /// Air-broadened Lorentz half width at 296 K and 1 atm (cm⁻¹/atm).
    pub gamma_air: f64,
    /// Self-broadened half width at 296 K and 1 atm (cm⁻¹/atm).
    pub gamma_self: f64,
    /// Lower-state energy (cm⁻¹).
    pub e_lower: f64,
    /// Temperature exponent of the air width.
    pub n_air: f64,
    /// Air pressure shift at 296 K (cm⁻¹/atm).
    pub delta_air: f64,
}

fn field(rec: &str, a: usize, b: usize) -> &str {
    rec.get(a..b).unwrap_or("").trim()
}

fn number(rec: &str, a: usize, b: usize, what: &str, at: &dyn Fn() -> String) -> Result<f64> {
    let s = field(rec, a, b);
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => bail!("{}: {what} '{s}' is not a number", at()),
    }
}

/// Parse one 160-character record (at least the first 67 characters, up
/// to the air pressure shift). `None` for a blank line.
pub fn parse_record(rec: &str, at: &dyn Fn() -> String) -> Result<Option<Line>> {
    if rec.trim().is_empty() {
        return Ok(None);
    }
    if !rec.is_ascii() {
        bail!("{}: the record is not ASCII", at());
    }
    if rec.len() < 67 {
        bail!(
            "{}: a record has 160 characters (at least 67 up to the pressure shift), this one {}",
            at(),
            rec.len()
        );
    }
    let molecule: u8 = match field(rec, 0, 2).parse() {
        Ok(m) if m > 0 => m,
        _ => bail!("{}: molecule number '{}'", at(), field(rec, 0, 2)),
    };
    let isotopologue = match rec.as_bytes()[2] {
        c @ b'1'..=b'9' => c - b'0',
        b'0' => 10,
        c @ b'A'..=b'Z' => c - b'A' + 11,
        c => bail!("{}: isotopologue '{}'", at(), c as char),
    };
    let nu = number(rec, 3, 15, "wavenumber", at)?;
    let s = number(rec, 15, 25, "intensity", at)?;
    let gamma_air = number(rec, 35, 40, "air width", at)?;
    let gamma_self = number(rec, 40, 45, "self width", at)?;
    let e_lower = number(rec, 45, 55, "lower-state energy", at)?;
    let n_air = number(rec, 55, 59, "temperature exponent", at)?;
    let delta_air = number(rec, 59, 67, "pressure shift", at)?;
    if nu <= 0.0 || s < 0.0 || gamma_air < 0.0 || gamma_self < 0.0 {
        bail!(
            "{}: wavenumber, intensity and widths must not be negative",
            at()
        );
    }
    Ok(Some(Line {
        molecule,
        isotopologue,
        nu,
        s,
        gamma_air,
        gamma_self: if gamma_self > 0.0 {
            gamma_self
        } else {
            gamma_air
        },
        e_lower,
        n_air,
        delta_air,
    }))
}

/// Which lines of a file to keep.
#[derive(Debug, Clone, Copy)]
pub struct Filter {
    /// Wavenumber window (cm⁻¹).
    pub nu: [f64; 2],
    /// Smallest intensity at 296 K kept (0: all).
    pub min_s296: f64,
}

/// Counts of a read.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadCounts {
    /// Records read.
    pub records: u64,
    /// Lines kept.
    pub kept: u64,
    /// Lines left out because the lower-state energy is unknown (negative).
    pub unknown_energy: u64,
}

/// Read the lines of a `.par` file inside the filter, appending to `out`.
pub fn read_par(path: &Path, filter: Filter, out: &mut Vec<Line>) -> Result<ReadCounts> {
    let f = std::fs::File::open(path)
        .map_err(|e| anyhow::anyhow!("cannot open line list {}: {e}", path.display()))?;
    let mut counts = ReadCounts::default();
    let mut rd = BufReader::with_capacity(1 << 20, f);
    let mut buf = String::new();
    let mut lineno = 0u64;
    loop {
        buf.clear();
        let n = rd
            .read_line(&mut buf)
            .map_err(|e| anyhow::anyhow!("{}: read error: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        lineno += 1;
        let rec = buf.trim_end_matches(['\n', '\r']);
        let at = || format!("{}:{lineno}", path.display());
        let Some(l) = parse_record(rec, &at)? else {
            continue;
        };
        counts.records += 1;
        if l.e_lower < 0.0 {
            counts.unknown_energy += 1;
            continue;
        }
        if l.nu < filter.nu[0] || l.nu > filter.nu[1] || l.s < filter.min_s296 {
            continue;
        }
        counts.kept += 1;
        out.push(l);
    }
    Ok(counts)
}

/// Write lines as 160-character records (the fields this module reads;
/// the quantum numbers, error codes and statistical weights blank or 0).
pub fn write_par(path: &Path, lines: &[Line]) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    for l in lines {
        let iso = match l.isotopologue {
            1..=9 => (b'0' + l.isotopologue) as char,
            10 => '0',
            i => (b'A' + i - 11) as char,
        };
        let rec = format!(
            "{:2}{}{}{}{}{}{}{}{}{}",
            l.molecule,
            iso,
            fortran_f(l.nu, 12, 6),
            fortran_e(l.s),
            fortran_e(0.0),
            fortran_f(l.gamma_air, 5, 4),
            fortran_f(l.gamma_self, 5, 3),
            fortran_f(l.e_lower, 10, 4),
            fortran_f(l.n_air, 4, 2),
            fortran_f(l.delta_air, 8, 6)
        );
        writeln!(w, "{rec:<160}")?;
    }
    w.flush()?;
    Ok(())
}

/// `x` as Fortran Fw.d: the leading zero dropped when the field is full
/// (`.0757`, `-.002345`), as the HITRAN files write them.
fn fortran_f(x: f64, w: usize, d: usize) -> String {
    let mut s = format!("{x:.d$}");
    if s.len() > w {
        if let Some(r) = s.strip_prefix("0.") {
            s = format!(".{r}");
        } else if let Some(r) = s.strip_prefix("-0.") {
            s = format!("-.{r}");
        }
    }
    format!("{s:>w$}")
}

/// `x` as Fortran E10.3 (`1.234E-21`).
fn fortran_e(x: f64) -> String {
    if x == 0.0 {
        return " 0.000E+00".into();
    }
    let e = x.abs().log10().floor() as i32;
    let mut m = x / 10f64.powi(e);
    let mut e = e;
    if (m.abs() * 1000.0).round() >= 10000.0 {
        m /= 10.0;
        e += 1;
    }
    let sign = if e < 0 { '-' } else { '+' };
    let s = format!("{m:5.3}E{sign}{:02}", e.abs());
    format!("{s:>10}")
}

/// Molar masses (g/mol) of the isotopologues of H₂O, CO₂ and CO, in the
/// HITRAN order (AFGL codes 161, 181, 171, 162, 182, 172, 262; 626, 636,
/// 628, 627, 638, 637, 828, 827, 727, 838, 837, 737; 26, 36, 28, 27, 38,
/// 37): sums of the atomic masses (CODATA/AME), for the Doppler width.
pub fn molar_mass(molecule: u8, isotopologue: u8) -> Option<f64> {
    const H2O: [f64; 7] = [
        18.010_565, 20.014_811, 19.014_780, 19.016_740, 21.020_985, 20.020_956, 20.022_915,
    ];
    const CO2: [f64; 12] = [
        43.989_830, 44.993_185, 45.994_076, 44.994_045, 46.997_431, 45.997_400, 47.998_322,
        46.998_291, 45.998_262, 49.001_675, 48.001_646, 47.001_618,
    ];
    const CO: [f64; 6] = [
        27.994_915, 28.998_270, 29.999_161, 28.999_130, 31.002_516, 30.002_485,
    ];
    let i = usize::from(isotopologue).checked_sub(1)?;
    match molecule {
        1 => H2O.get(i).copied(),
        2 => CO2.get(i).copied(),
        5 => CO.get(i).copied(),
        _ => None,
    }
}

/// Name of a HITRAN molecule number.
pub fn molecule_name(m: u8) -> &'static str {
    match m {
        1 => "H2O",
        2 => "CO2",
        3 => "O3",
        4 => "N2O",
        5 => "CO",
        6 => "CH4",
        7 => "O2",
        8 => "NO",
        13 => "OH",
        _ => "?",
    }
}

/// HITRAN number of a molecule name.
pub fn molecule_number(name: &str) -> Option<u8> {
    Some(match name {
        "H2O" => 1,
        "CO2" => 2,
        "O3" => 3,
        "N2O" => 4,
        "CO" => 5,
        "CH4" => 6,
        "O2" => 7,
        "NO" => 8,
        "OH" => 13,
        _ => return None,
    })
}

/// The total internal partition sum Q(T) of an isotopologue.
#[derive(Debug, Clone)]
pub enum Partition {
    /// A table (T, Q) on increasing temperatures, linear between the
    /// points: the TIPS files of HITRAN (`q<n>.txt`, two columns), Gamache
    /// et al., JQSRT 271 (2021) 107713.
    Table(Vec<(f64, f64)>),
    /// `Q(T) = Q(296 K) (T/296)^p`: the rigid-rotor limit (p = 1 for linear
    /// molecules, 1.5 for others), for synthetic line lists and checks only.
    Power(f64),
}

impl Partition {
    /// Read a TIPS table: lines of "T Q", '#' starts a comment.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("cannot read partition sums {}: {e}", path.display()))?;
        let mut t = Vec::new();
        for (i, l) in text.lines().enumerate() {
            let l = l.split('#').next().unwrap_or("").trim();
            if l.is_empty() {
                continue;
            }
            let mut it = l.split_whitespace();
            let (Some(a), Some(b)) = (it.next(), it.next()) else {
                bail!("{}:{}: expected two columns T Q", path.display(), i + 1);
            };
            let (Ok(a), Ok(b)) = (a.parse::<f64>(), b.parse::<f64>()) else {
                bail!("{}:{}: '{l}' is not two numbers", path.display(), i + 1);
            };
            if !(a.is_finite() && b.is_finite() && b > 0.0) {
                bail!(
                    "{}:{}: T and Q must be finite, Q > 0",
                    path.display(),
                    i + 1
                );
            }
            if let Some(&(p, _)) = t.last()
                && a <= p
            {
                bail!("{}:{}: temperatures must increase", path.display(), i + 1);
            }
            t.push((a, b));
        }
        if t.len() < 2 || t[0].0 > T_REF || t[t.len() - 1].0 < T_REF {
            bail!(
                "{}: the table must hold at least two points and span 296 K",
                path.display()
            );
        }
        Ok(Self::Table(t))
    }

    /// Q(T)/Q(296 K).
    pub fn ratio(&self, temp: f64) -> Result<f64> {
        match self {
            Self::Power(p) => Ok((temp / T_REF).powf(*p)),
            Self::Table(t) => Ok(table(t, temp)? / table(t, T_REF)?),
        }
    }
}

fn table(t: &[(f64, f64)], x: f64) -> Result<f64> {
    let (lo, hi) = (t[0].0, t[t.len() - 1].0);
    if !(lo..=hi).contains(&x) {
        bail!("partition sums are tabulated from {lo} to {hi} K, not at {x} K");
    }
    let i = t.partition_point(|p| p.0 <= x).clamp(1, t.len() - 1);
    let (a, b) = (t[i - 1], t[i]);
    let f = (x - a.0) / (b.0 - a.0);
    Ok(a.1 + f * (b.1 - a.1))
}

/// The partition sums of the isotopologues of a calculation. An
/// isotopologue without its own entry takes the ratio Q(T)/Q(296) of the
/// first isotopologue of its molecule (minor isotopologues carry little of
/// the intensity; the run record lists them).
#[derive(Debug, Clone, Default)]
pub struct PartitionSet {
    /// By (molecule, isotopologue).
    pub by_iso: BTreeMap<(u8, u8), Partition>,
}

impl PartitionSet {
    /// The partition sum of an isotopologue, or of the first one of its
    /// molecule.
    pub fn get(&self, molecule: u8, iso: u8) -> Option<&Partition> {
        self.by_iso
            .get(&(molecule, iso))
            .or_else(|| self.by_iso.get(&(molecule, 1)))
    }
}

/// The intensity at temperature T (cm⁻¹/(molecule cm⁻²)) from the one at
/// 296 K, with `qr = Q(T)/Q(296)`: Boltzmann population of the lower state
/// and stimulated emission (Rothman et al. 1998, eq. A11).
#[inline]
pub fn intensity(l: &Line, temp: f64, qr: f64) -> f64 {
    let boltz = (-C2 * l.e_lower * (1.0 / temp - 1.0 / T_REF)).exp();
    let stim = (1.0 - (-C2 * l.nu / temp).exp()) / (1.0 - (-C2 * l.nu / T_REF).exp());
    l.s * boltz * stim / qr
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn record_round_trip() {
        let l = Line {
            molecule: 2,
            isotopologue: 11,
            nu: 2349.143_250,
            s: 3.523e-18,
            gamma_air: 0.0757,
            gamma_self: 0.098,
            e_lower: 1234.5678,
            n_air: 0.75,
            delta_air: -0.002_345,
        };
        let dir = std::env::temp_dir().join(format!("foehn-par-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.par");
        write_par(
            &p,
            &[
                l,
                Line {
                    isotopologue: 10,
                    s: 9.999_6e-30,
                    ..l
                },
            ],
        )
        .unwrap();
        let text = std::fs::read_to_string(&p).unwrap();
        assert!(text.lines().all(|r| r.len() == 160));
        let mut v = Vec::new();
        let c = read_par(
            &p,
            Filter {
                nu: [0.0, 1e9],
                min_s296: 0.0,
            },
            &mut v,
        )
        .unwrap();
        assert_eq!(c.kept, 2);
        assert_eq!(v[0], l);
        assert_eq!(v[1].isotopologue, 10);
        assert!((v[1].s / 1.0e-29 - 1.0).abs() < 1e-12);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn broken_records_are_errors() {
        let at = || "f:1".to_string();
        assert!(parse_record("short", &at).is_err());
        let good = format!(
            "{:<160}",
            " 21 2349.143250 3.523E-18 0.000E+00.07570.098 1234.56780.75-.002345"
        );
        assert!(parse_record(&good, &at).unwrap().is_some());
        let bad = good.replacen("3.523E-18", "3.523X-18", 1);
        assert!(parse_record(&bad, &at).is_err());
        assert!(parse_record("   ", &at).unwrap().is_none());
    }

    #[test]
    fn intensity_at_the_reference_temperature() {
        let l = Line {
            molecule: 1,
            isotopologue: 1,
            nu: 1500.0,
            s: 1e-20,
            gamma_air: 0.1,
            gamma_self: 0.4,
            e_lower: 800.0,
            n_air: 0.7,
            delta_air: 0.0,
        };
        assert!((intensity(&l, T_REF, 1.0) - 1e-20).abs() < 1e-35);
        // the Boltzmann factor raises a high lower state at high T
        let p = Partition::Power(1.5);
        let s1500 = intensity(&l, 1500.0, p.ratio(1500.0).unwrap());
        let expect = 1e-20
            * (-C2 * 800.0 * (1.0 / 1500.0 - 1.0 / 296.0)).exp()
            * (1.0 - (-C2 * 1500.0 / 1500.0f64).exp())
            / (1.0 - (-C2 * 1500.0 / 296.0f64).exp())
            / (1500.0f64 / 296.0).powf(1.5);
        assert!((s1500 / expect - 1.0).abs() < 1e-14);
    }
}
