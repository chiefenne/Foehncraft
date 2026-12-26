//! GPU plan G0: the copies between the flow device and the host are booked
//! by the source file that asked for them (`timings.host_transfers` in
//! `flow.json`, "Host transfers" in the run-time table). The same code path
//! runs on every device, so a CPU run gives the counts and bytes of a GPU
//! run; these tests check the book on the CPU device.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_particles::Tracker;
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
/// its counts and bytes do not depend on the thread count. More iterations
/// of a steady run on the device book no more copies (the matrix of each
/// multigrid setup stays there), more steps of a volume of fluid do.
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
    // the resistances of the porous region go to the device once (the sink
    // runs there, D498 stage D): its file is in the book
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
    assert_eq!((nc, bc), (na, ba), "copies of {ic} and {ia} iterations");
    let steps = |n: usize| {
        let mut c = case("vof_dam_break.toml", 100, 2);
        c.time.as_mut().unwrap().steps = Some(n);
        copies(&run_case(&c, &format!("dam{n}")))
    };
    let ((n1, b1), (n2, b2)) = (steps(1), steps(2));
    assert!(
        n2 > n1 && b2 > b1,
        "{n1} -> {n2} copies, {b1} -> {b2} bytes"
    );
}

/// D498 stage D: the sink of the wicks runs on the device, the matrices of
/// the coupled solver are compared there, the interfaces of the regions
/// copy their own cells and faces, and the velocity gradient stays in the
/// flow, which no viscous heating asks for. On this small pipe, where most
/// cells lie at an interface, these files copied 21.0, 21.5, 27.3 and 42.2
/// cell fields per iteration before, and 0.0, 14.0, 14.5 and 12.2 now.
#[test]
fn heat_pipe_loops_stay_on_the_device() {
    let r = run_case(&case("heat_pipe_flat_3d.toml", 20, 1), "heat_pipe");
    let its = r.solves[0].iterations as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let fields = |name: &str| {
        let bytes: u64 = book
            .iter()
            .filter(|(file, _)| file.ends_with(name))
            .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
            .sum();
        bytes as f64 / (8 * cells * its) as f64
    };
    let of = ["porous.rs", "coupled.rs", "conduction.rs", "cht.rs"].map(fields);
    eprintln!("cell fields per iteration: {of:.2?}");
    for (copied, bound) in of.into_iter().zip([0.1, 17.0, 18.0, 16.0]) {
        assert!(
            copied < bound,
            "porous, coupled, conduction, cht copied {of:.2?} cell fields per iteration"
        );
    }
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

/// A transient case of the examples with text replaced, run for `steps`
/// time steps.
fn stepped(file: &str, edits: &[(&str, &str)], steps: usize) -> FlowCase {
    // A Windows checkout has CRLF line ends; the edits are written with \n.
    let mut text = std::fs::read_to_string(cases().join(file))
        .unwrap()
        .replace("\r\n", "\n");
    for (old, new) in edits {
        assert!(text.contains(old), "{file}: no `{old}`");
        text = text.replace(old, new);
    }
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    let t = c.time.as_mut().unwrap();
    t.end_time = None;
    t.steps = Some(steps);
    c.run.threads = Some(2);
    c
}

/// Whole cell fields per time step that the source files ending in one of
/// `files` copied between the device and the host.
fn fields_per_step(r: &FlowReport, files: &[&str]) -> f64 {
    let s = &r.solves[0];
    let steps = s.transient.as_ref().unwrap().steps as u64;
    let bytes: u64 = s
        .timings
        .host_transfers
        .iter()
        .filter(|(file, _)| files.iter().any(|f| file.ends_with(f)))
        .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
        .sum();
    bytes as f64 / (8 * s.cells as u64 * steps) as f64
}

/// GPU plan G6: the wall model of an LES runs per wall face on the device
/// (the velocity at the exchange cells, the friction velocity and the
/// corrected subgrid viscosity stay there), so its module no longer copies
/// the velocity and the subgrid viscosity every step: 22.3 cell fields per
/// step on this channel before (20 steps), 1.3 after (the setup).
#[test]
fn les_wall_model_stays_on_the_device() {
    let r = run_case(
        &stepped("les_channel_wmles_re1000.toml", &[], 20),
        "wall_model",
    );
    let fields = fields_per_step(&r, &["/les.rs", "/les_wall.rs"]);
    eprintln!("les.rs + les_wall.rs: {fields:.2} cell fields per step");
    assert!(
        fields < 3.0,
        "the wall model copied {fields:.2} cell fields per step"
    );
    // with the time filter and the stress correction too (set in the case
    // itself: a text edit across lines would depend on the line ends of
    // the checkout)
    let mut c = stepped("les_channel_wmles_re1000.toml", &[], 20);
    let w = c.les.as_mut().unwrap().wall_model.as_mut().unwrap();
    w.time_filter = 0.5;
    w.tssc = true;
    w.tssc_average = Some(0.25);
    let r = run_case(&c, "wall_model_tssc");
    let fields = fields_per_step(&r, &["/les.rs", "/les_wall.rs"]);
    assert!(
        fields < 3.0,
        "the filtered, corrected wall model copied {fields:.2} cell fields per step"
    );
}

/// GPU plan G6: the thermal wall model reads and writes only the wall
/// faces and their cells (gathered and scattered by index) instead of whole
/// fields: the energy module of the heated channel copied 69.2 cell fields
/// per step before, 30.4 after.
#[test]
fn les_thermal_wall_model_copies_only_wall_faces() {
    let r = run_case(
        &stepped("les_channel_wmles_heated_re1000.toml", &[], 20),
        "wall_model_heated",
    );
    let fields = fields_per_step(&r, &["/scalar.rs"]);
    eprintln!("scalar.rs: {fields:.1} cell fields per step");
    assert!(
        fields < 40.0,
        "the energy module of the heated channel copied {fields:.1} cell fields per step"
    );
}

/// GPU plan G6: the shear-layer-adapted length Δ_SLA and the shielded blend
/// of the σ model with the RANS eddy viscosity are kernels: the hybrid
/// module copies its lengths once at the start (3.0 cell fields per step in
/// 10 steps) instead of the velocity gradient and the eddy viscosity every
/// step (74.3 before).
#[test]
fn hybrid_length_and_blend_stay_on_the_device() {
    let r = run_case(
        &stepped(
            "les_channel_iddes_re1000.toml",
            &[(
                "model = \"iddes\"",
                "model = \"shielded-sigma\"\nlength = \"sla\"",
            )],
            10,
        ),
        "hybrid_shielded",
    );
    let fields = fields_per_step(&r, &["/hybrid.rs"]);
    eprintln!("hybrid.rs: {fields:.1} cell fields per step");
    assert!(
        fields < 5.0,
        "the hybrid module copied {fields:.1} cell fields per step"
    );
}

/// GPU plan G6: after its first step a synthetic inflow sends its eddies
/// to the device and takes back the velocity of its inlet faces; the
/// boundary velocity of the whole mesh is no longer uploaded every step.
#[test]
fn synthetic_inflow_copies_only_its_inlet() {
    let r = run_case(
        &stepped("les_synthetic_inflow_box.toml", &[], 20),
        "synthetic_inflow",
    );
    let s = &r.solves[0];
    let steps = s.transient.as_ref().unwrap().steps as u64;
    let (file, t) = s
        .timings
        .host_transfers
        .iter()
        .find(|(file, _)| file.ends_with("/synthetic.rs"))
        .expect("no copies of the synthetic inflow in the book");
    assert!(t.total.uploads >= steps - 1, "{file}: {:?}", t.total);
    let fields = fields_per_step(&r, &["/synthetic.rs"]);
    eprintln!("synthetic.rs: {fields:.3} cell fields per step");
    assert!(
        fields < 0.2,
        "the synthetic inflow copied {fields:.3} cell fields per step"
    );
}

/// GPU plan G8: a two-way coupled spray reads the gas for its parcel
/// passes as the few fields the parcels see (velocity, its gradient, k and
/// ω), the coupling lag and the closing step gather the gas at the spray
/// cells, and the momentum sources go to their rows on the device. Before,
/// every pass copied the whole host state twice and every momentum
/// assembly moved 21 whole fields: 468 cell fields per time step on this
/// room, 98 after.
#[test]
fn a_two_way_spray_copies_the_gas_of_its_parcels_only() {
    let mut c = case("spray_two_way.toml", 0, 1);
    c.time.as_mut().unwrap().steps = Some(20);
    let r = run_case(&c, "spray_two_way");
    let steps = r.solves[0].transient.as_ref().unwrap().steps as u64;
    let cells = r.solves[0].cells as u64;
    let book = &r.solves[0].timings.host_transfers;
    let per_step = |bytes: u64| bytes as f64 / (8 * cells * steps) as f64;
    let all = per_step(
        book.values()
            .map(|t| t.total.bytes_down + t.total.bytes_up)
            .sum(),
    );
    let spray = per_step(
        book.iter()
            .filter(|(file, _)| file.ends_with("spray.rs"))
            .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
            .sum(),
    );
    eprintln!("all files: {all:.1} cell fields per step, spray.rs: {spray:.1}");
    assert_eq!(steps, 20);
    assert!(
        all < 150.0,
        "the two-way spray copied {all:.1} cell fields per step ({steps} steps, {cells} cells)"
    );
    // the passes: 12 fields of the velocity and its gradient and the two of
    // the turbulence model per pass, at most 3 passes per step, and the
    // values of the spray cells
    assert!(
        spray < 60.0,
        "spray.rs copied {spray:.1} cell fields per step"
    );
    // the spray rows of the run-time table: the parcel passes were timed
    let s = r.solves[0].timings.spray;
    assert!(s.parcels > 0.0 && s.gas > 0.0 && s.closing > 0.0, "{s:?}");
}

/// GPU plan G8, second part: the parcels of a spray that the tracking
/// kernel covers (sphere drag, no dispersion, evaporation or breakup) move
/// as an entry of the flow device, where the gas velocity and its gradient
/// are. A pass sends the packed parcels and takes their results; no field
/// of the gas comes to the host for them, and a one-way spray step needs
/// no host state.
#[test]
fn the_parcels_of_a_covered_spray_move_on_the_flow_device() {
    let fields = |r: &FlowReport, file: &str| {
        let s = &r.solves[0];
        let steps = s.transient.as_ref().unwrap().steps as u64;
        s.timings
            .host_transfers
            .iter()
            .filter(|(f, _)| f.ends_with(file))
            .map(|(_, t)| t.total.bytes_down + t.total.bytes_up)
            .sum::<u64>() as f64
            / (8 * s.cells as u64 * steps) as f64
    };
    // one way: the step copied the whole host state for the parcels
    // (simplec.rs 65 fields per step, 34 without)
    let mut c = case("spray_duct.toml", 0, 1);
    c.spray.tracker = Tracker::Kernel;
    c.time.as_mut().unwrap().steps = Some(20);
    let r = run_case(&c, "spray_duct_device");
    let s = r.solves[0].timings.spray;
    let state = fields(&r, "simplec.rs");
    eprintln!("one way: {s:?}, simplec.rs {state:.1} fields per step");
    assert!(s.tracks > 0, "{s:?}");
    assert_eq!((s.kernel_tracks, s.device_tracks), (s.tracks, s.tracks));
    assert!(state < 45.0, "the host state: {state:.1} fields per step");
    // two way: every pass copied the velocity, its gradient and the two
    // turbulence fields (14 fields, three passes per step)
    let mut c = case("spray_two_way.toml", 0, 1);
    c.spray.tracker = Tracker::Kernel;
    c.time.as_mut().unwrap().steps = Some(20);
    let r = run_case(&c, "spray_two_way_device");
    let s = r.solves[0].timings.spray;
    let spray = fields(&r, "spray.rs");
    eprintln!("two way: {s:?}, spray.rs {spray:.1} fields per step");
    // the packed parcels and their results, the values at the spray cells
    // (20 measured; 38 with the gas fields of every pass)
    assert!(spray < 32.0, "spray.rs copied {spray:.1} fields per step");
    assert!(s.tracks > 0, "{s:?}");
    assert_eq!((s.kernel_tracks, s.device_tracks), (s.tracks, s.tracks));
    // the gas for the parcels is no longer fetched: the timer of the gas
    // sees the heat of the energy equation alone, and this case has none
    assert!(s.gas < 0.2 * s.parcels, "{s:?}");
    // with turbulent dispersion (stage 2): the eddies are drawn on the
    // device from k and ω where they are, with the normal numbers the host
    // sends with each parcel; every pass copied 14 gas fields before
    let mut c = case("spray_dispersion.toml", 0, 1);
    c.spray.tracker = Tracker::Kernel;
    c.time.as_mut().unwrap().steps = Some(20);
    let r = run_case(&c, "spray_dispersion_device");
    let s = r.solves[0].timings.spray;
    let spray = fields(&r, "spray.rs");
    eprintln!("dispersion: {s:?}, spray.rs {spray:.1} fields per step");
    assert!(s.tracks > 0, "{s:?}");
    assert_eq!((s.kernel_tracks, s.device_tracks), (s.tracks, s.tracks));
    // (12 measured; 28 with the gas fields of every pass)
    assert!(spray < 20.0, "spray.rs copied {spray:.1} fields per step");
    // drops that evaporate (stage 3): the d² law, the film by the 1/3 rule
    // and the vapour records in the kernel; the parcels read the vapour
    // fraction and the temperature where the equations keep them. The
    // saturation limiter still reads temperature, vapour and face fluxes
    // on the host, and the packed parcels of this small mesh are about as
    // many numbers as the gas fields the host tracker fetched: the copies
    // of the spray module stay what they were (120 fields per step before,
    // with every track on the host; 123 after)
    let mut c = case("spray_evaporation.toml", 0, 1);
    c.spray.tracker = Tracker::Kernel;
    c.time.as_mut().unwrap().steps = Some(20);
    let r = run_case(&c, "spray_evaporation_device");
    let s = r.solves[0].timings.spray;
    let spray = fields(&r, "spray.rs");
    eprintln!("evaporation: {s:?}, spray.rs {spray:.1} fields per step");
    assert!(s.tracks > 0, "{s:?}");
    assert_eq!((s.kernel_tracks, s.device_tracks), (s.tracks, s.tracks));
    assert!(spray < 160.0, "spray.rs copied {spray:.1} fields per step");
    // by default the host tracks the parcels: the kernel is slower where
    // measured (`[spray] tracker`)
    let mut c = case("spray_two_way.toml", 0, 1);
    c.time.as_mut().unwrap().steps = Some(5);
    let r = run_case(&c, "spray_two_way_host");
    let s = r.solves[0].timings.spray;
    assert!(s.tracks > 0, "{s:?}");
    assert_eq!((s.kernel_tracks, s.device_tracks), (0, 0));
}

/// GPU plan G3: on a deforming mesh the all-speed terms of the pressure
/// correction, the energy source and the density refresh take the device
/// path of a mesh at rest, with the flux relative to the moving faces and
/// the grid mass flux formed on the device: the all-speed files of the
/// adiabatic piston copied 128.0 cell fields per outer iteration in 30
/// steps on main before G3, 45.1 after.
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

/// GPU plan, the plastics stages of step 41: the laws of the melt run on the
/// device and their states stay there. What a run copies for them is what
/// its output reads: a steady run at the end, a run in time the viscosity
/// and the crystals or the cure once per step, for the balance of the step.
/// Nothing goes back to the device.
#[test]
fn the_laws_of_plastics_stay_on_the_device() {
    let of = |r: &FlowReport| {
        let book = &r.solves[0].timings.host_transfers;
        let names = ["rheology.rs", "crystallisation.rs", "cure.rs", "fibres.rs"];
        names.map(|n| {
            let mut sum = (0, 0);
            for (_, t) in book.iter().filter(|(f, _)| f.ends_with(n)) {
                sum.0 += t.total.downloads;
                sum.1 += t.total.uploads;
            }
            sum
        })
    };
    let mut bad = Vec::new();
    for file in [
        "power_law_slit.toml",
        "crystallisation_cooling.toml",
        "cure_insulated.toml",
        "mould_filling_fibres.toml",
    ] {
        let mut steady = false;
        let mut go = |n: usize| {
            let mut c = case(file, 8, 1);
            steady = c.time.is_none();
            match c.time.as_mut() {
                Some(t) => {
                    t.steps = Some(n);
                    t.end_time = None;
                }
                None => c.solver.max_iterations = n,
            }
            of(&run_case(&c, &format!("{file}{n}")))
        };
        let (a, b) = (go(5), go(10));
        println!("{file}: {a:?}, {b:?}");
        // the viscosity per face and per cell and the shear rate, the
        // crystallinity, the degree of cure: once per balance
        let steps = if steady { 0 } else { 5 };
        let most = [3 * steps, steps, steps, 0];
        for ((a, b), most) in a.iter().zip(&b).zip(most) {
            if b.0 > a.0 + most || b.1 != a.1 {
                bad.push(file);
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?} copy more than the balances read");
}
