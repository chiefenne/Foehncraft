//! MPI step W7 (D93, D84): a run on 2 to 4 ranks (threads of this
//! process) writes the output files of the run on one rank byte for byte:
//! the residuals, the ledger, the probes, the log columns of the run
//! record, the fields and the restart file; the result summary differs
//! only in the rank count of its provenance. Part 1: steady laminar runs;
//! part 2: passive scalars, the energy equation, k-ω SST and k-ε, the
//! rotating frame and transient runs; then the rotating zones of `[[mrf]]`
//! (steady and the transient frozen rotor).

use foehncraft_flow::engine::{self, RunOptions};
use std::path::Path;

const CASE: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "poly"
dimension = 2
upper = [3.0, 1.0, 0.1]
cells = [30, 10, 1]
perturb = 0.3
[mesh]
renumber = "rcm"
[fluid]
density = 1.0
viscosity = 0.01
[initial]
potential_flow = true
[boundary.xmin]
type = "velocity-inlet"
velocity = [1.0, 0.0, 0.0]
[boundary.xmax]
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
velocity = [-1.0, 0.0, 0.0]
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[solver]
tolerance = 1e-30
max_iterations = 30
log_every = 5
[verification]
require_convergence = false
[solver.momentum]
limiter = "venkatakrishnan"
[balance]
every = 10
[[output.probes]]
name = "eddy"
point = [2.5, 0.8, 0.05]
[log]
columns = ["residual.momentum", "probe.eddy.velocity_x", "max.velocity_magnitude", "boundary.xmax.mass_flow"]
[run]
restart_every = 20
"#;

fn run(dir: &Path, ranks: usize) -> serde_json::Value {
    run_text(CASE, dir, ranks)
}

fn run_text(text: &str, dir: &Path, ranks: usize) -> serde_json::Value {
    let mut case = foehncraft_flow::case::FlowCase::from_toml(text, &std::env::temp_dir()).unwrap();
    case.run.rank_count = ranks;
    case.run.threads = Some(ranks);
    let out = engine::run(&case, "w7", dir, &RunOptions::default(), |_| {}).unwrap();
    // a transient run on a variable density books no storage in the mass
    // check of its verification (RUN007, a gap of stage 7c): its files
    // still compare
    let checked = text.contains("[time]") && text.contains("density = \"variable\"");
    assert!(
        out.exit_code() == 0
            || checked
                && out
                    .summary
                    .diagnostics
                    .iter()
                    .all(|d| d.severity != foehncraft_flow::diag::Severity::Error
                        || d.code == "RUN007"),
        "{ranks} ranks: {:?}",
        out.summary.diagnostics
    );
    let mut v = serde_json::to_value(&out.summary).unwrap();
    assert_eq!(v["provenance"]["ranks"], ranks);
    v["provenance"] = serde_json::Value::Null;
    // the hashes of the files without timings or settings
    if let Some(files) = v["files"].as_array_mut() {
        files.retain(|f| {
            !matches!(
                f["name"].as_str().unwrap_or(""),
                "flow.log"
                    | "flow.md"
                    | "flow.json"
                    | "run.jsonl"
                    | "case.resolved.toml"
                    | "ranks.vtkhdf"
            )
        });
    }
    v
}

/// The rows of the run record that do not carry timings.
fn record(dir: &Path) -> Vec<String> {
    std::fs::read_to_string(dir.join("run.jsonl"))
        .unwrap()
        .lines()
        .filter_map(|l| {
            let v: serde_json::Value = serde_json::from_str(l).ok()?;
            let kind = v["type"].as_str()?.to_string();
            matches!(
                kind.as_str(),
                "iteration" | "step" | "balance" | "balance_run" | "table_row"
            )
            .then(|| l.to_string())
        })
        .collect()
}

#[test]
fn steady_run_on_ranks_writes_the_files_of_one_rank() {
    let base = std::env::temp_dir().join(format!("foehn-w7-run-{}", std::process::id()));
    let one = base.join("1");
    let reference = run(&one, 1);
    let files = [
        "residuals.csv",
        "balance.csv",
        "probes.csv",
        "boundaries.csv",
        #[cfg(feature = "hdf5")]
        "fields.vtkhdf",
        #[cfg(feature = "hdf5")]
        "restart.h5",
    ];
    for n in 2..=4 {
        let dir = base.join(n.to_string());
        let summary = run(&dir, n);
        for f in files {
            let (a, b) = (one.join(f), dir.join(f));
            if !a.exists() {
                assert!(!b.exists(), "{f} only on {n} ranks");
                continue;
            }
            assert!(
                std::fs::read(&a).unwrap() == std::fs::read(&b).unwrap(),
                "{f} on {n} ranks differs from one rank"
            );
        }
        assert_eq!(record(&one), record(&dir), "run.jsonl rows on {n} ranks");
        assert_eq!(
            summary["solves"], reference["solves"],
            "result.json solves on {n} ranks"
        );
        assert_eq!(
            summary["files"].as_array().map(Vec::len),
            reference["files"].as_array().map(Vec::len)
        );
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// The bytes of `path`; of balance.csv without the columns `except`.
fn without_columns(path: &Path, name: &str, except: &[&str]) -> Vec<u8> {
    let bytes = std::fs::read(path).unwrap();
    if except.is_empty() || name != "balance.csv" {
        return bytes;
    }
    let text = String::from_utf8(bytes).unwrap();
    let mut drop: Vec<usize> = Vec::new();
    let mut header = true;
    let mut out = String::new();
    for line in text.lines() {
        if line.starts_with('#') {
            out.push_str(line);
        } else {
            let cols: Vec<&str> = line.split(',').collect();
            if header {
                header = false;
                drop = (0..cols.len())
                    .filter(|&i| except.contains(&cols[i]))
                    .collect();
            }
            let keep: Vec<&str> = cols
                .iter()
                .enumerate()
                .filter(|(i, _)| !drop.contains(i))
                .map(|(_, c)| *c)
                .collect();
            out.push_str(&keep.join(","));
        }
        out.push('\n');
    }
    out.into_bytes()
}

/// Runs `text` on one rank and on each of `ranks` ranks and checks that
/// every file of `files` (where one rank writes it), the rows of the run
/// record and the solves of the result summary are those of one rank.
fn same_as_one_rank(tag: &str, text: &str, files: &[&str], ranks: &[usize]) {
    same_as_one_rank_except(tag, text, files, ranks, &[]);
}

/// [`same_as_one_rank`] with the columns `except` of balance.csv left out
/// of the comparison.
fn same_as_one_rank_except(
    tag: &str,
    text: &str,
    files: &[&str],
    ranks: &[usize],
    except: &[&str],
) {
    let base = std::env::temp_dir().join(format!("foehn-w7-{tag}-{}", std::process::id()));
    let one = base.join("1");
    let reference = run_text(text, &one, 1);
    for &n in ranks {
        let dir = base.join(n.to_string());
        let summary = run_text(text, &dir, n);
        for f in files {
            let (a, b) = (one.join(f), dir.join(f));
            assert!(
                a.exists(),
                "{tag}: one rank wrote no {f}: {:?}",
                std::fs::read_dir(&one)
                    .map(|d| d
                        .filter_map(|e| e.ok())
                        .map(|e| e.file_name())
                        .collect::<Vec<_>>())
                    .unwrap_or_default()
            );
            assert!(
                without_columns(&a, f, except) == without_columns(&b, f, except),
                "{tag}: {f} on {n} ranks differs from one rank"
            );
        }
        // the rows of the run record and the solves of the result carry the
        // same first-law columns
        if except.is_empty() {
            assert_eq!(
                record(&one),
                record(&dir),
                "{tag}: run.jsonl rows on {n} ranks"
            );
            assert_eq!(
                summary["solves"], reference["solves"],
                "{tag}: result.json solves on {n} ranks"
            );
        }
        assert_eq!(
            summary["files"].as_array().map(Vec::len),
            reference["files"].as_array().map(Vec::len),
            "{tag}: the number of files on {n} ranks"
        );
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// The channel of [`CASE`] with a passive scalar and the energy equation
/// (a heated lower wall), the turbulence model `model`, the `[output]`
/// keys `output` and the tables `extra`.
fn physics_case(model: &str, output: &str, extra: &str) -> String {
    let mut text = CASE
        .replace(
            "viscosity = 0.01\n",
            "viscosity = 0.01\nspecific_heat = 1000.0\nconductivity = 0.05\n",
        )
        .replace(
            "[[output.probes]]",
            &format!("[output]\n{output}\n[[output.probes]]"),
        );
    if model != "laminar" {
        text = text.replace(
            "potential_flow = true\n",
            "potential_flow = true\nturbulence_intensity = 0.05\nviscosity_ratio = 10.0\n",
        );
        text.push_str(&format!("[turbulence]\nmodel = \"{model}\"\n"));
    }
    format!(
        r#"{text}
[energy]
initial = 300.0
[boundary.xmin.energy]
temperature = 300.0
[boundary.ymin.energy]
temperature = 330.0
[scalars.c]
diffusivity = 0.01
initial = 0.0
[boundary.xmin.scalar.c]
value = 1.0
[boundary.ymin.scalar.c]
value = 0.0
{extra}
"#
    )
}

const STEADY_FILES: &[&str] = &[
    "residuals.csv",
    "balance.csv",
    "boundaries.csv",
    "wall_ymin.csv",
    "wall_ymax.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
];

const TRANSIENT_FILES: &[&str] = &[
    "history.csv",
    "heat.csv",
    "balance.csv",
    "probes.csv",
    "forces.csv",
    "boundaries.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "fields_000004.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
];

#[test]
fn steady_scalars_energy_and_sst_on_ranks_write_the_files_of_one_rank() {
    same_as_one_rank(
        "sst",
        &physics_case("k-omega-sst", "", ""),
        STEADY_FILES,
        &[2, 3],
    );
}

#[test]
fn steady_k_epsilon_in_a_rotating_frame_on_ranks_writes_the_files_of_one_rank() {
    same_as_one_rank(
        "keps-frame",
        &physics_case(
            "k-epsilon",
            "",
            "[flow]\nframe_rotation = [0.0, 0.0, 0.4]\n",
        ),
        STEADY_FILES,
        &[2, 4],
    );
}

#[test]
fn transient_run_on_ranks_writes_the_files_of_one_rank() {
    let text = physics_case(
        "laminar",
        "fields_every = 4",
        "[time]\nscheme = \"bdf2\"\ntime_step = 0.05\nsteps = 8\n",
    )
    .replace("restart_every = 20", "restart_every = 4");
    same_as_one_rank("transient", &text, TRANSIENT_FILES, &[2, 3]);
}

#[test]
fn adaptive_transient_sst_run_on_ranks_writes_the_files_of_one_rank() {
    let text = physics_case(
        "k-omega-sst",
        "fields_every = 4",
        "[time]\nscheme = \"bdf2\"\ntime_step = 0.02\nsteps = 6\nadaptive = true\n\
         max_cfl = 2.0\n",
    );
    same_as_one_rank("transient-sst", &text, TRANSIENT_FILES, &[2]);
}

#[test]
fn refuses_what_does_not_run_on_ranks_yet() {
    let mut case = foehncraft_flow::case::FlowCase::from_toml(CASE, &std::env::temp_dir()).unwrap();
    case.run.rank_count = 2;
    case.run.ranks = vec![2];
    let err = foehncraft_flow::ranks::supported_run(&case).unwrap_err();
    assert!(
        err.to_string().contains("the check of [run] ranks"),
        "{err}"
    );
}

/// The channel of [`CASE`] with a three-species mixture (CH₄ in air at the
/// inlet, air in the channel; N₂ the closure species) and the tables
/// `extra`. `variable`: an ideal gas whose density, c_p, λ and μ follow the
/// mixture and the temperature (stage 7c, SF1), with the energy equation
/// and a heated lower wall; otherwise the fluid's constant properties.
fn species_case(variable: bool, extra: &str) -> String {
    let mut text = CASE.replace(
        "[[output.probes]]",
        "[output]\nwall_csv = false\n[[output.probes]]",
    );
    let energy = if variable {
        text = text
            .replace(
                "[fluid]\ndensity = 1.0\nviscosity = 0.01\n",
                "[materials.gas]\nkind = \"gas\"\nmolar_mass = 0.0289647\n\
                 density = { form = \"ideal-gas\", source = \"ideal gas\" }\n\
                 specific_heat = 1005.0\nconductivity = 0.0263\nviscosity = 1.85e-5\n\
                 [fluid]\nmaterial = \"gas\"\ntemperature = 300.0\n\
                 operating_pressure = 101325.0\npressure_values = \"gauge\"\n",
            )
            .replace("outlet\"\npressure = 101325.0", "outlet\"\npressure = 0.0")
            .replace("velocity = [1.0, 0.0, 0.0]", "velocity = [0.02, 0.0, 0.0]")
            .replace(
                "velocity = [-1.0, 0.0, 0.0]",
                "velocity = [-0.02, 0.0, 0.0]",
            );
        "[energy]\ninitial = 300.0\ndensity = \"variable\"\n\
         [boundary.xmin.energy]\ntemperature = 300.0\n\
         [boundary.ymin.energy]\ntemperature = 400.0\n\
         [boundary.ymax.energy]\nheat_flux = 0.0\n"
    } else {
        ""
    };
    let properties = if variable {
        ""
    } else {
        "properties = \"fluid\"\n"
    };
    format!(
        r#"{text}
{energy}
[species]
names = ["CH4", "O2", "N2"]
initial = {{ mole_fractions = {{ O2 = 0.21, N2 = 0.79 }} }}
{properties}schmidt = 0.7
[boundary.xmin.species]
mole_fractions = {{ CH4 = 0.3, O2 = 0.147, N2 = 0.553 }}
[solver.scalar]
limiter = "mlp"
{extra}
"#
    )
}

#[test]
fn steady_species_on_ranks_write_the_files_of_one_rank() {
    same_as_one_rank(
        "species",
        &species_case(false, ""),
        &[
            "residuals.csv",
            "balance.csv",
            "boundaries.csv",
            #[cfg(feature = "hdf5")]
            "fields.vtkhdf",
            #[cfg(feature = "hdf5")]
            "restart.h5",
        ],
        &[2, 3],
    );
}

/// The columns of balance.csv that the first law of a mixture takes from
/// the sensible enthalpy h_s(T, Y) of the boundary faces and the enthalpy of
/// the diffusing species: one rank only (see `mixture_h` in scalar.rs); on
/// ranks the material's h_s stays, so these columns differ from one rank.
/// Everything else of the file is bitwise that of one rank.
const MIXTURE_FIRST_LAW: &[&str] = &[
    "E_in",
    "E_out",
    "dE_dt",
    "first_law_balance",
    "first_law_relative",
];

#[test]
fn steady_species_on_a_variable_density_on_ranks_write_the_files_of_one_rank() {
    same_as_one_rank_except(
        "species-rho",
        &species_case(true, ""),
        &[
            "residuals.csv",
            "balance.csv",
            "boundaries.csv",
            #[cfg(feature = "hdf5")]
            "fields.vtkhdf",
        ],
        &[2, 4],
        MIXTURE_FIRST_LAW,
    );
}

const SPECIES_TRANSIENT_FILES: &[&str] = &[
    "history.csv",
    "balance.csv",
    "probes.csv",
    "boundaries.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "fields_000003.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
];

/// The transient form of [`species_case`]: BDF2, 6 steps, fields every 3.
fn species_transient(variable: bool, extra: &str) -> String {
    species_case(
        variable,
        &format!("[time]\nscheme = \"bdf2\"\ntime_step = 0.5\nsteps = 6\n{extra}"),
    )
    .replace("[output]\n", "[output]\nfields_every = 3\n")
    .replace("restart_every = 20", "restart_every = 3")
}

#[test]
fn transient_species_with_statistics_on_ranks_write_the_files_of_one_rank() {
    let text = species_transient(
        false,
        "[output.statistics]\nstart = 1.0\nbatches = 2\nfields = true\n",
    );
    let mut files = SPECIES_TRANSIENT_FILES.to_vec();
    files.push("statistics.csv");
    #[cfg(feature = "hdf5")]
    files.push("statistics.vtkhdf");
    same_as_one_rank("species-statistics", &text, &files, &[2, 3]);
}

#[test]
fn transient_species_on_a_variable_density_on_ranks_write_the_files_of_one_rank() {
    same_as_one_rank_except(
        "species-rho-transient",
        &species_transient(true, ""),
        SPECIES_TRANSIENT_FILES,
        &[2, 3],
        MIXTURE_FIRST_LAW,
    );
}

/// A parabolic inlet profile split between ranks: the channel of [`CASE`]
/// turned tall, so that the cuts of the partition run across the inlet;
/// the profile spans the whole inlet on every rank, as on one rank (before
/// the fix each rank spread a parabola over its own part of the inlet).
#[test]
fn parabolic_inlet_split_between_ranks_writes_the_files_of_one_rank() {
    let text = CASE
        .replace("upper = [3.0, 1.0, 0.1]", "upper = [1.0, 3.0, 0.1]")
        .replace("cells = [30, 10, 1]", "cells = [10, 30, 1]")
        .replace(
            "type = \"velocity-inlet\"\nvelocity = [1.0, 0.0, 0.0]",
            "type = \"velocity-inlet\"\nprofile = \"parabolic\"\nmax_velocity = 1.5\n\
             profile_axes = [\"y\"]",
        )
        .replace("point = [2.5, 0.8, 0.05]", "point = [0.8, 2.5, 0.05]");
    assert!(text.contains("parabolic"));
    same_as_one_rank(
        "parabolic",
        &text,
        &[
            "residuals.csv",
            "balance.csv",
            "boundaries.csv",
            #[cfg(feature = "hdf5")]
            "fields.vtkhdf",
        ],
        &[2, 4],
    );
}

/// Laminar Taylor–Couette flow with the inner half of the gap a rotating
/// zone (`[[mrf]]`, D55): the frame flux on the faces between ranks needs
/// the zone of the halo cells, the torque and the shaft power of the rotor
/// are log columns. `extra` is appended (a `[time]` table, a turbulence
/// model).
fn mrf_case(extra: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.annulus]
r_inner = 0.05
r_outer = 0.10
depth = 0.01
n_theta = 30
n_r = 8
rotor_layers = 4
[mesh]
renumber = "rcm"
[fluid]
density = 1.0
viscosity = 5e-4
specific_heat = 1000.0
conductivity = 0.05
[constants]
spin = 10.0
[flow]
convection = true
[initial]
pressure = 101325.0
[[mrf]]
zone = "rotor"
axis = [0.0, 0.0, 1.0]
omega = 10.0
[boundary.inner]
type = "wall"
velocity = ["-spin * y", "spin * x", 0.0]
[boundary.inner.energy]
temperature = 320.0
[boundary.outer]
type = "wall"
[boundary.outer.energy]
temperature = 300.0
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[energy]
initial = 300.0
[solver]
tolerance = 1e-30
max_iterations = 30
log_every = 5
[verification]
require_convergence = false
[balance]
every = 10
[[output.probes]]
name = "gap"
point = [0.0, 0.07, 0.005]
[log]
columns = ["residual.momentum", "probe.gap.velocity_y", "rotor.rotor.torque", "rotor.rotor.power"]
[run]
restart_every = 10
{extra}
"#
    )
}

#[test]
fn steady_mrf_zone_on_ranks_writes_the_files_of_one_rank() {
    same_as_one_rank(
        "mrf",
        &mrf_case(""),
        &[
            "residuals.csv",
            "balance.csv",
            "boundaries.csv",
            "wall_inner.csv",
            "wall_outer.csv",
            #[cfg(feature = "hdf5")]
            "fields.vtkhdf",
            #[cfg(feature = "hdf5")]
            "restart.h5",
        ],
        &[2, 3, 4],
    );
}

#[test]
fn transient_frozen_rotor_with_sst_on_ranks_writes_the_files_of_one_rank() {
    let text = mrf_case(
        "[time]\nscheme = \"bdf2\"\ntime_step = 0.02\nsteps = 6\n\
         [turbulence]\nmodel = \"k-omega-sst\"\n[output]\nfields_every = 3\n",
    )
    .replace(
        "pressure = 101325.0\n",
        "pressure = 101325.0\nturbulence_intensity = 0.05\nviscosity_ratio = 10.0\n",
    )
    .replace("restart_every = 10", "restart_every = 3");
    same_as_one_rank(
        "mrf-transient",
        &text,
        &[
            "history.csv",
            "balance.csv",
            "probes.csv",
            "boundaries.csv",
            #[cfg(feature = "hdf5")]
            "fields.vtkhdf",
            #[cfg(feature = "hdf5")]
            "fields_000003.vtkhdf",
            #[cfg(feature = "hdf5")]
            "restart.h5",
        ],
        &[2, 3],
    );
}

/// The Taylor–Couette gap with the inner half a sliding rotor in conformal
/// stepping (D182): 32 sectors, one sector per step, so a rotor cell lands
/// on a cell of another rank and the old levels of its time terms come
/// from there. A passive scalar is carried by the rotor; `extra` adds a
/// turbulence model.
fn sliding_case(extra: &str) -> String {
    format!(
        r#"
case_format = "0.7"
[mesh.annulus]
r_inner = 0.05
r_outer = 0.10
depth = 0.01
n_theta = 32
n_r = 8
rotor_layers = 4
[mesh]
renumber = "rcm"
[fluid]
density = 1.0
viscosity = 5e-4
[constants]
spin = 10.0
[flow]
convection = true
[time]
scheme = "bdf2"
time_step = 0.019634954084936207
steps = 8
start_time = 0.0
[[sliding]]
zone = "rotor"
axis = [0.0, 0.0, 1.0]
omega = 10.0
[boundary.inner]
type = "wall"
velocity = ["-spin * y", "spin * x", 0.0]
[boundary.inner.scalar.dye]
value = 1.0
[boundary.outer]
type = "wall"
[boundary.zmin]
type = "symmetry"
[boundary.zmax]
type = "symmetry"
[scalars.dye]
diffusivity = 1e-4
initial = 0.0
[solver]
tolerance = 1e-10
max_iterations = 3000
[balance]
every = 4
[[output.probes]]
name = "gap"
point = [0.0, 0.07, 0.005]
[log]
columns = ["probe.gap.velocity_y", "rotor.rotor.angle", "rotor.rotor.torque"]
[output]
fields_every = 4
[run]
restart_every = 4
{extra}
"#
    )
}

const SLIDING_FILES: &[&str] = &[
    "history.csv",
    "balance.csv",
    "probes.csv",
    "boundaries.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "fields_000004.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
];

#[test]
fn sliding_mesh_in_conformal_stepping_on_ranks_writes_the_files_of_one_rank() {
    same_as_one_rank("sliding", &sliding_case(""), SLIDING_FILES, &[2, 3, 4]);
}

#[test]
fn turbulent_sliding_mesh_on_ranks_writes_the_files_of_one_rank() {
    let text = sliding_case("[turbulence]\nmodel = \"k-omega-sst\"\n").replace(
        "[flow]\n",
        "[initial]\nturbulence_intensity = 0.05\nviscosity_ratio = 10.0\n[flow]\n",
    );
    same_as_one_rank("sliding-sst", &text, SLIDING_FILES, &[3]);
}

/// The sliding mesh by imprinting (D182 variant B): a rotor of 32 sectors
/// and a stator of 48, the mesh built again at the rotor angle of every
/// step.
fn imprint_case(extra: &str) -> String {
    sliding_case(extra)
        .replace("n_theta = 32\n", "n_theta = 32\nn_theta_stator = 48\n")
        .replace(
            "[[sliding]]\nzone = \"rotor\"\n",
            "[[sliding]]\nzone = \"rotor\"\nrotor_interface = \"rotor_interface\"\n\
             stator_interface = \"stator_interface\"\n",
        )
        .replace(
            "[solver]\n",
            "[solver]\nextrapolation = false\nouter_iterations = 3\n",
        )
}

/// (a moving mesh writes no restart file yet)
const IMPRINT_FILES: &[&str] = &[
    "history.csv",
    "balance.csv",
    "probes.csv",
    "boundaries.csv",
    "forces.csv",
    "wall_inner.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "fields_000004.vtkhdf",
];

#[test]
fn sliding_mesh_by_imprinting_on_ranks_writes_the_files_of_one_rank() {
    same_as_one_rank("imprint", &imprint_case(""), IMPRINT_FILES, &[2, 3]);
}

/// Two fluids on the sliding mesh (L3): α, the density levels and the mass
/// fluxes go to the ranks of the new faces in every step; and with a turning
/// frame in the rotor zone in place of the moving mesh.
#[test]
fn volume_of_fluid_with_rotating_zones_on_ranks_writes_the_files_of_one_rank() {
    let two = "[vof]\nsurface_tension = 0.02\n\
               [vof.scalar_diffusivity]\ndye = [1e-4, 0.0]\n\
               [[vof.phase]]\nname = \"water\"\ndensity = 1000.0\nviscosity = 1.0\n\
               [[vof.phase]]\nname = \"oil\"\ndensity = 800.0\nviscosity = 0.5\n\
               [[vof.region]]\nshape = \"box\"\nlower = [-1.0, -1.0, -1.0]\nupper = [1.0, 0.01, 1.0]\n";
    let text = imprint_case(two).replace("\"bdf2\"", "\"bdf1\"");
    let files: Vec<&str> = IMPRINT_FILES.iter().chain(&["vof.csv"]).copied().collect();
    let frame = sliding_case(two)
        .replace("[[sliding]]", "[[mrf]]")
        .replace(", \"rotor.rotor.angle\", \"rotor.rotor.torque\"", "");
    std::thread::scope(|s| {
        s.spawn(|| same_as_one_rank("vof-imprint", &text, &files, &[2, 3]));
        s.spawn(|| same_as_one_rank("vof-mrf", &frame, &files, &[3]));
    });
}

#[test]
fn turbulent_sliding_mesh_by_imprinting_on_ranks_writes_the_files_of_one_rank() {
    let text = imprint_case("[turbulence]\nmodel = \"k-omega-sst\"\n").replace(
        "[flow]\n",
        "[initial]\nturbulence_intensity = 0.05\nviscosity_ratio = 10.0\n[flow]\n",
    );
    same_as_one_rank("imprint-sst", &text, IMPRINT_FILES, &[4]);
}

#[test]
fn the_check_of_ranks_refuses_a_sliding_mesh() {
    let mut case =
        foehncraft_flow::case::FlowCase::from_toml(&imprint_case(""), &std::env::temp_dir())
            .unwrap();
    case.run.rank_count = 2;
    foehncraft_flow::ranks::supported_run(&case).unwrap();
    case.run.rank_count = 1;
    case.run.ranks = vec![2];
    let err = foehncraft_flow::ranks::supported(&case).unwrap_err();
    assert!(err.to_string().contains("sliding"), "{err}");
}

/// The breathing channel of motion_channel_ranks.toml (stage MS0 part 2),
/// smaller and shorter: a deforming mesh with walls, a dye stripe and a
/// restart file at step 10.
fn motion_case() -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow/motion_channel_ranks.toml");
    std::fs::read_to_string(p)
        .unwrap()
        .replace("\r\n", "\n")
        .replace("cells = [48, 16, 1]", "cells = [24, 8, 1]")
        .replace("end_time = 1.5", "end_time = 0.2")
        .replace("restart_at = [75]", "restart_at = [10]")
        .replace("fields_every = 75", "fields_every = 10")
}

const MOTION_FILES: &[&str] = &[
    "history.csv",
    "balance.csv",
    "probes.csv",
    "boundaries.csv",
    "forces.csv",
    "wall_ymin.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "fields_000010.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
    #[cfg(feature = "hdf5")]
    "restart_000010.h5",
];

/// MS0 part 2: every rank moves the whole mesh and keeps the partition of
/// the start; the files, the restart files with the nodes and the old
/// volumes among them, are those of one rank byte for byte.
#[test]
fn deforming_mesh_on_ranks_writes_the_files_of_one_rank() {
    same_as_one_rank("motion", &motion_case(), MOTION_FILES, &[2, 3]);
}

/// The breathing channel with an upper wall that swings along its normal
/// (the wall rows of the pressure gradient, crate::buoyancy "Walls that
/// accelerate"): the cells at the rank borders take the wall part of the
/// balanced force from the rank that owns them, so the files are those of
/// one rank byte for byte here too.
#[test]
fn walls_that_accelerate_on_ranks_write_the_files_of_one_rank() {
    let old = "\"amp * sin(pi * x) * sin(2 * pi * y) * sin(freq * t)\"";
    let text = motion_case();
    assert!(text.contains(old), "the case no longer moves so");
    // (a quarter of the swing: the channel then keeps its volume to the
    // 10⁻⁶ of the mass check of the run)
    let text = text.replace(
        old,
        "\"0.25 * amp * sin(pi * x) * (y / 0.5) * sin(freq * t)\"",
    );
    same_as_one_rank("motion-walls", &text, MOTION_FILES, &[2, 3]);
}

/// MS0 part 2 (D42, D93): a restart file of the deforming mesh written on
/// three ranks continues on two and on one, and both end bitwise as the
/// run without the interruption.
#[cfg(feature = "hdf5")]
#[test]
fn deforming_mesh_restart_on_ranks_continues_bit_identically() {
    let base = std::env::temp_dir().join(format!("foehn-w7-motion-restart-{}", std::process::id()));
    let text = motion_case();
    let full = base.join("full");
    run_text(&text, &full, 3);
    let from = full.join("restart_000010.h5");
    let cont = text.replace(
        "restart_at = [10]",
        &format!("restart = '{}'", from.display()),
    );
    for n in [2, 1] {
        let dir = base.join(format!("cont{n}"));
        run_text(&cont, &dir, n);
        for f in ["restart.h5", "fields.vtkhdf"] {
            assert!(
                std::fs::read(full.join(f)).unwrap() == std::fs::read(dir.join(f)).unwrap(),
                "{f} of the run continued on {n} ranks differs"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// MPI step W10: a wall-resolved LES of a plane channel, periodic in x
/// (the mass flow held) and in z, with the σ model, the explicit
/// Runge–Kutta step and statistics with spectra over the homogeneous planes;
/// the cuts of 2 and 3 ranks run through the periodic pairs.
const PERIODIC_LES: &str = r#"
case_format = "0.7"
[mesh.generate]
type = "hex"
dimension = 3
upper = [3.0, 2.0, 1.5]
cells = [12, 12, 8]
[mesh.generate.grading.y]
ratio = 4.0
symmetric = true
[fluid]
density = 1.0
viscosity = 5e-3
[boundary.xmin]
type = "periodic"
partner = "xmax"
mass_flow = 3.0
[boundary.xmax]
type = "periodic"
[boundary.ymin]
type = "wall"
[boundary.ymax]
type = "wall"
[boundary.zmin]
type = "periodic"
partner = "zmax"
[boundary.zmax]
type = "periodic"
[initial]
velocity = ["1.5*y*(2-y) + 0.3*sin(4*z)*cos(2*x)*y*(2-y)", "0.1*sin(2*x)*sin(4*z)*y*y*(2-y)*(2-y)", "0.2*cos(4*z)*sin(2*x)*y*(2-y)"]
[solver]
algorithm = "piso"
correctors = 2
rhie_chow = "transient"
[solver.momentum]
scheme = "central"
kinetic_energy_preserving = true
[les]
model = "sigma"
[time]
scheme = "rk3"
time_step = 0.02
steps = 8
[balance]
every = 2
[output]
fields_every = 4
[output.statistics]
start = 0.05
homogeneous = ["x", "z"]
spectra = true
[run]
restart_every = 4
"#;

#[test]
fn periodic_les_channel_with_statistics_on_ranks_writes_the_files_of_one_rank() {
    let files: &[&str] = &[
        "history.csv",
        "balance.csv",
        "statistics_profile.csv",
        "statistics_spectra_x.csv",
        "statistics_spectra_z.csv",
        "statistics_correlation_x.csv",
        "statistics_correlation_z.csv",
        #[cfg(feature = "hdf5")]
        "fields.vtkhdf",
        #[cfg(feature = "hdf5")]
        "fields_000004.vtkhdf",
        #[cfg(feature = "hdf5")]
        "restart.h5",
    ];
    same_as_one_rank("periodic-les", PERIODIC_LES, files, &[2, 3]);
}

/// MPI step W10: a periodic pair in the heat-flux mode of D109 still runs
/// on one rank only, and a run on ranks stops with a message before it
/// starts.
#[test]
fn a_periodic_pair_in_the_heat_flux_mode_is_refused_on_ranks() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow/channel_heated_periodic.toml");
    // one mesh (the sweep over levels does not run on ranks either)
    let text = std::fs::read_to_string(&p)
        .unwrap()
        .replace("levels = [0, 1, 2]", "");
    assert!(
        text.contains("periodic = \"heat-flux\""),
        "the case no longer uses the mode"
    );
    let mut case =
        foehncraft_flow::case::FlowCase::from_toml(&text, &std::env::temp_dir()).unwrap();
    case.run.rank_count = 2;
    let dir = std::env::temp_dir().join(format!("foehn-w10-heat-flux-{}", std::process::id()));
    let said = match engine::run(&case, "w10", &dir, &RunOptions::default(), |_| {}) {
        Err(e) => format!("{e:#}"),
        Ok(out) => format!("exit {} {:?}", out.exit_code(), out.summary.diagnostics),
    };
    let _ = std::fs::remove_dir_all(&dir);
    assert!(said.contains("W10") && said.contains("heat-flux"), "{said}");
}

/// The files of a short run compared by [`gravity_case`].
const GRAVITY_FILES: &[&str] = &[
    "balance.csv",
    "boundaries.csv",
    #[cfg(feature = "hdf5")]
    "fields.vtkhdf",
    #[cfg(feature = "hdf5")]
    "restart.h5",
];

/// An example case with the replacements `edits` (each must occur).
fn example(name: &str, edits: &[(&str, &str)]) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/cases/flow")
        .join(format!("{name}.toml"));
    // (a checkout on Windows ends the lines with \r\n)
    let mut text = std::fs::read_to_string(&path)
        .unwrap()
        .replace("\r\n", "\n");
    for (a, b) in edits {
        assert!(text.contains(a), "{name}: no `{a}`");
        text = text.replace(a, b);
    }
    text
}

/// Runs `text` on one rank and on `ranks` and compares its files.
fn gravity_case(tag: &str, text: &str, more: &[&str], ranks: &[usize]) {
    let files: Vec<&str> = GRAVITY_FILES.iter().chain(more).copied().collect();
    same_as_one_rank(tag, text, &files, ranks);
}

/// Two fluids (L3) on ranks: a collapsing water column with surface tension
/// on polyhedra, BDF2.
#[test]
fn volume_of_fluid_on_ranks_writes_the_files_of_one_rank() {
    let text = example(
        "vof_dam_break",
        &[
            ("type = \"hex\"", "type = \"poly\"\nperturb = 0.2"),
            ("[168, 45, 1]", "[42, 12, 1]"),
            ("\"bdf1\"", "\"bdf2\""),
            ("time_step = 2.5e-4", "time_step = 1e-3"),
            ("steps = 1200", "steps = 20"),
        ],
    );
    gravity_case("vof", &text, &["history.csv", "vof.csv"], &[2, 3, 4]);
}

/// The same column on a wall with a contact angle: the turned gradients of
/// the cells at the wall across the cuts.
#[test]
fn volume_of_fluid_with_a_contact_angle_on_ranks_writes_the_files_of_one_rank() {
    let text = example(
        "vof_dam_break",
        &[
            ("[168, 45, 1]", "[42, 12, 1]"),
            ("[vof]\n", "[vof]\ncontact_angle = { ymin = 50.0 }\n"),
            ("time_step = 2.5e-4", "time_step = 1e-3"),
            ("steps = 1200", "steps = 20"),
        ],
    );
    gravity_case("vof-contact", &text, &["history.csv", "vof.csv"], &[2, 3]);
}

/// The Rayleigh-Taylor layer: the periodic pair lies on the cuts.
#[test]
fn periodic_volume_of_fluid_on_ranks_writes_the_files_of_one_rank() {
    let text = example(
        "vof_rayleigh_taylor",
        &[
            ("[256, 128, 1]", "[48, 24, 1]"),
            (
                "scheme = \"thinc\"",
                "scheme = \"cicsam\"\nsurface_tension = 1e-3",
            ),
            (
                "time_step = 2.5e-3\nsteps = 1400",
                "time_step = 2e-2\nsteps = 20",
            ),
        ],
    );
    gravity_case("vof-periodic", &text, &["history.csv", "vof.csv"], &[2, 3]);
}

/// The piston wave maker: the volume of fluid on a deforming mesh, the
/// projection of the fluxes of the moving wall and its acceleration.
#[test]
fn volume_of_fluid_on_a_deforming_mesh_on_ranks_writes_the_files_of_one_rank() {
    let text = example(
        "vof_wave_maker",
        &[
            ("[560, 50, 1]", "[70, 20, 1]"),
            ("t0 = 1.0 ", "t0 = 0.1 "),
            (
                "time_step = 2.0e-3\nsteps = 2500",
                "time_step = 1.0e-2\nsteps = 20",
            ),
        ],
    );
    gravity_case("vof-moving", &text, &["history.csv", "vof.csv"], &[2, 3]);
}

/// The first steps of film boiling with 40 x 40 cells.
fn boiling() -> String {
    example(
        "vof_film_boiling",
        &[
            ("0.23605322655027455", "0.07868440885009152"),
            ("[80, 240, 1]", "[40, 40, 1]"),
            ("steps = 5000", "steps = 12"),
        ],
    )
}

/// Evaporation (MP2): the interface cells, their latent heat and the rates
/// that move off the interface across the cuts.
#[test]
fn evaporating_volume_of_fluid_on_ranks_writes_the_files_of_one_rank() {
    gravity_case(
        "vof-boiling",
        &boiling(),
        &["history.csv", "vof.csv", "heat.csv"],
        &[2, 3],
    );
}

/// Two fluids with a turbulence model: the viscosity of the mixture and the
/// damping at the interface, with a wave maker (k-ω SST on a deforming mesh)
/// and with evaporation (k-ε).
#[test]
fn turbulent_volume_of_fluid_on_ranks_writes_the_files_of_one_rank() {
    let wave = example(
        "vof_wave_maker",
        &[
            ("[560, 50, 1]", "[70, 20, 1]"),
            ("t0 = 1.0 ", "t0 = 0.1 "),
            (
                "time_step = 2.0e-3\nsteps = 2500",
                "time_step = 1.0e-2\nsteps = 20",
            ),
        ],
    );
    for (name, text, model, files) in [
        (
            "vof-sst",
            wave,
            "k-omega-sst",
            &["history.csv", "vof.csv"][..],
        ),
        (
            "vof-keps",
            boiling(),
            "k-epsilon",
            &["history.csv", "vof.csv", "heat.csv"],
        ),
    ] {
        let text = format!("{text}\n[turbulence]\nmodel = \"{model}\"\n");
        gravity_case(name, &text, files, &[2, 3]);
    }
}

/// A volume-of-fluid run with a phase change written on three ranks goes on
/// on two and on one, bitwise as the run without the stop.
#[cfg(feature = "hdf5")]
#[test]
fn volume_of_fluid_restart_on_ranks_continues_bit_identically() {
    let base = std::env::temp_dir().join(format!("foehn-w7-vof-restart-{}", std::process::id()));
    let text = boiling();
    let full = base.join("full");
    run_text(&format!("{text}\n[run]\nrestart_at = [6]\n"), &full, 3);
    let from = full.join("restart_000006.h5");
    let cont = format!("{text}\n[run]\nrestart = '{}'\n", from.display());
    for n in [2, 1] {
        let dir = base.join(format!("cont{n}"));
        run_text(&cont, &dir, n);
        for f in ["restart.h5", "fields.vtkhdf"] {
            assert!(
                std::fs::read(full.join(f)).unwrap() == std::fs::read(dir.join(f)).unwrap(),
                "{f} of the run continued on {n} ranks differs"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// Buoyancy on ranks (stage 7b, 7c): a steady Boussinesq cavity (the
/// coupled algorithm) and a channel with the static pressure at its outlet; methane that
/// rises in air (the variable density, transient).
#[test]
fn buoyant_flow_on_ranks_writes_the_files_of_one_rank() {
    let short = "\n[verification]\nrequire_convergence = false\n";
    let cavity = example(
        "natural_convection_cavity_ra1e5",
        &[
            (
                "levels = [0, 1, 2]\nrequire_convergence = true",
                "require_convergence = false",
            ),
            ("max_iterations = 3000", "max_iterations = 25"),
        ],
    );
    let channel = example(
        "buoyancy_channel_static",
        &[("max_iterations = 2000", "max_iterations = 40")],
    ) + short;
    gravity_case("cavity", &cavity, &["residuals.csv"], &[2, 3]);
    gravity_case("channel", &channel, &["residuals.csv"], &[3]);
    let methane = species_transient(true, "[gravity]\nvector = [0.0, -9.81, 0.0]\n");
    same_as_one_rank_except(
        "methane",
        &methane,
        SPECIES_TRANSIENT_FILES,
        &[2, 3],
        MIXTURE_FIRST_LAW,
    );
}
