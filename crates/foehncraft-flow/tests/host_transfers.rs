//! GPU plan G0: the copies between the flow device and the host are booked
//! by the source file that asked for them (`timings.host_transfers` in
//! `flow.json`, "Host transfers" in the run-time table). The same code path
//! runs on every device, so a CPU run gives the counts and bytes of a GPU
//! run; these tests check the book on the CPU device.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn case(file: &str, iterations: usize, threads: usize) -> FlowCase {
    let text = std::fs::read_to_string(cases().join(file)).unwrap();
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    c.solver.max_iterations = iterations;
    c.run.threads = Some(threads);
    c
}

fn run_case(c: &FlowCase, name: &str) -> FlowReport {
    let dir = std::env::temp_dir().join(format!(
        "foehncraft_transfers_{name}_{}",
        std::process::id()
    ));
    let rep = run(c, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

fn copies(r: &FlowReport) -> (u64, u64) {
    let b = &r.solves[0].timings.host_transfers;
    let n = b
        .values()
        .map(|t| t.total.downloads + t.total.uploads)
        .sum();
    let bytes = b
        .values()
        .map(|t| t.total.bytes_down + t.total.bytes_up)
        .sum();
    (n, bytes)
}

/// The book names source files of the crates, counts whole f64 values, and
/// its counts and bytes do not depend on the thread count; more iterations
/// book more copies.
#[test]
fn transfers_are_booked_by_source_file() {
    let a = run_case(&case("porous_darcy_block.toml", 20, 1), "one");
    let b = run_case(&case("porous_darcy_block.toml", 20, 3), "three");
    let c = run_case(&case("porous_darcy_block.toml", 40, 1), "longer");
    let book = &a.solves[0].timings.host_transfers;
    assert!(!book.is_empty(), "no transfers booked");
    for (file, t) in book {
        assert!(
            file.starts_with("foehncraft-") && file.ends_with(".rs"),
            "key {file}"
        );
        assert_eq!(t.total.bytes_down % 8, 0, "{file}");
        assert_eq!(t.total.bytes_up % 8, 0, "{file}");
        assert!(t.total.seconds >= 0.0, "{file}");
        // the lines add up to the file
        let mut sum = foehncraft_flow::device::TransferRow::default();
        for r in t.lines.values() {
            sum.add(r);
        }
        assert_eq!(
            (sum.downloads, sum.uploads, sum.bytes_down, sum.bytes_up),
            (
                t.total.downloads,
                t.total.uploads,
                t.total.bytes_down,
                t.total.bytes_up
            ),
            "{file}"
        );
    }
    // the sink of the porous region goes through the host once per outer
    // iteration (heat pipe stage HP9): its file is in the book
    assert!(
        book.keys().any(|k| k.ends_with("porous.rs")),
        "porous.rs not in {:?}",
        book.keys().collect::<Vec<_>>()
    );
    let (na, ba) = copies(&a);
    assert_eq!((na, ba), copies(&b), "the book depends on the thread count");
    let (nc, bc) = copies(&c);
    let (ia, ic) = (a.solves[0].iterations, c.solves[0].iterations);
    assert!(ic > ia, "{ia} and {ic} iterations");
    assert!(
        nc > na && bc > ba,
        "{na} -> {nc} copies, {ba} -> {bc} bytes"
    );
}

/// GPU plan G1a: the bulk temperature of a periodic heat-flux pair picks
/// the values of its plane on the device (`gather`), so the scalar path
/// copies a few values per iteration, not whole fields: fewer than four
/// cell fields per iteration in all (the whole-field gathers took eleven).
#[test]
fn a_periodic_plane_copies_only_its_faces() {
    let r = run_case(&case("channel_heated_periodic.toml", 20, 1), "periodic");
    let its = r.solves[0].iterations as u64;
    let book = &r.solves[0].timings.host_transfers;
    let scalar = book
        .iter()
        .find(|(k, _)| k.ends_with("scalar.rs"))
        .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
        .unwrap_or(0);
    let cells = r.solves[0].cells as u64;
    assert!(
        scalar < 4 * 8 * cells * its,
        "scalar.rs copied {scalar} bytes in {its} iterations of {cells} cells"
    );
}

/// GPU plan G1b: the all-speed terms of each pressure correction (rows of
/// the pressure matrix, compressibility fluxes, supersonic outflow faces,
/// shock terms, momentum density factor) run on the device, and the
/// boundaries gather only their edges, so the all-speed files copy fewer
/// cell fields per outer iteration (main before G1b: 137 on this wedge).
#[test]
fn all_speed_pressure_terms_stay_on_the_device() {
    let r = run_case(&case("wedge_mach2.toml", 20, 1), "wedge");
    let its = r.solves[0].iterations as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let bytes: u64 = book
        .iter()
        .filter(|(k, _)| k.contains("compressible"))
        .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
        .sum();
    let fields = bytes as f64 / (8 * cells * its) as f64;
    eprintln!("compressible files: {fields:.1} cell fields per iteration");
    assert!(
        fields < 100.0,
        "all-speed files copied {fields:.1} cell fields per iteration ({its} iterations, {cells} cells)"
    );
}

/// GPU plan G1c: the density refresh of the all-speed form takes the
/// boundary temperature and the Mach test of its face densities from the
/// device, and T and p cross once per refresh, so a subsonic all-speed run
/// copies fewer cell fields per outer iteration (main before G1c: 109.6 on
/// this cavity, 88.0 after).
#[test]
fn all_speed_density_refresh_stays_on_the_device() {
    let r = run_case(
        &case("cavity_re100_compressible.toml", 20, 1),
        "cavity_all_speed",
    );
    let its = r.solves[0].iterations as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let bytes: u64 = book
        .values()
        .map(|t| t.total.bytes_down + t.total.bytes_up)
        .sum();
    let fields = bytes as f64 / (8 * cells * its) as f64;
    eprintln!("all files: {fields:.1} cell fields per iteration");
    assert!(
        fields < 95.0,
        "the all-speed cavity copied {fields:.1} cell fields per iteration ({its} iterations, {cells} cells)"
    );
}

/// GPU plan G1d: the face loop of the total-energy source (kinetic energy,
/// its reconstruction, viscous work, the sum per cell) runs on the device,
/// so only the source per cell and its ledger parts cross to the host, not
/// the velocity, its gradients, the pressure and the fluxes: the subsonic
/// all-speed cavity copies fewer cell fields per outer iteration (main
/// before G1d: 88.0 on this cavity in 20 iterations, 62.8 after).
#[test]
fn all_speed_energy_source_stays_on_the_device() {
    let r = run_case(
        &case("cavity_re100_compressible.toml", 20, 1),
        "cavity_energy_source",
    );
    let its = r.solves[0].iterations as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let bytes: u64 = book
        .values()
        .map(|t| t.total.bytes_down + t.total.bytes_up)
        .sum();
    let fields = bytes as f64 / (8 * cells * its) as f64;
    eprintln!("all files: {fields:.1} cell fields per iteration");
    assert!(
        fields < 70.0,
        "the all-speed cavity copied {fields:.1} cell fields per iteration ({its} iterations, {cells} cells)"
    );
}

/// GPU plan G2: the energy assembly of a gas whose c_p and k do not follow
/// the temperature copies only ρ c_p, the source and the boundary
/// coefficients (ṁ c_p is a product on the device, the face conductivity
/// stays): the energy module (`scalar.rs`) of the all-speed cavity copied
/// about 30 cell fields per iteration before, 8 after.
#[test]
fn energy_assembly_stays_on_the_device() {
    let r = run_case(
        &case("cavity_re100_compressible.toml", 20, 1),
        "cavity_energy_assembly",
    );
    let its = r.solves[0].iterations as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let bytes: u64 = book
        .iter()
        .filter(|(file, _)| file.ends_with("scalar.rs"))
        .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
        .sum();
    let fields = bytes as f64 / (8 * cells * its) as f64;
    eprintln!("scalar.rs: {fields:.1} cell fields per iteration");
    assert!(
        fields < 12.0,
        "the energy module of the all-speed cavity copied {fields:.1} cell fields per iteration ({its} iterations, {cells} cells)"
    );
}

/// GPU plan G3: on a deforming mesh the all-speed terms of the pressure
/// correction, the energy source and the density refresh take the device
/// path of a mesh at rest, with the flux relative to the moving faces and
/// the grid mass flux formed on the device: the all-speed files of the
/// adiabatic piston copied 127.8 cell fields per outer iteration on main
/// before G3 (100 steps), 44.9 after.
#[test]
fn all_speed_moving_mesh_stays_on_the_device() {
    let text = std::fs::read_to_string(cases().join("compressible_piston_adiabatic.toml")).unwrap();
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    c.run.threads = Some(1);
    if let Some(t) = c.time.as_mut() {
        t.end_time = Some(30.0 * t.time_step);
    }
    let r = run_case(&c, "piston_all_speed");
    let s = &r.solves[0];
    let tr = s.transient.as_ref().expect("a transient run");
    let outer = (tr.outer_mean * tr.steps as f64).round().max(1.0);
    let cells = s.cells as f64;
    let bytes: u64 = s
        .timings
        .host_transfers
        .iter()
        .filter(|(k, _)| k.contains("compressible"))
        .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
        .sum();
    let fields = bytes as f64 / (8.0 * cells * outer);
    eprintln!("compressible files: {fields:.1} cell fields per outer iteration");
    assert!(
        fields < 70.0,
        "the all-speed piston copied {fields:.1} cell fields per outer iteration ({outer} outer iterations, {cells} cells)"
    );
}
