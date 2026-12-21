//! Coupled thermal radiation on a device (GPU plan G5): `[radiation]
//! device` moves the bundles of every call on the GPU of the flow, on the
//! CPU threads, or through the data path of the GPU on the CPU threads
//! (`cpu-device-path`: flat bundle records in, integer tallies out). The
//! tallies are whole numbers of quanta, so a run gives the same bits
//! wherever its bundles moved; these tests check that on the device data
//! path, and the book of the device in the summary.

use foehncraft_flow::case::{FlowCase, FlowReport, run};
use foehncraft_flow::radiation::{BundleDevice, RadiationSummary};
use std::path::{Path, PathBuf};

fn cases() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/cases/flow")
}

fn run_case(case: &FlowCase, name: &str) -> FlowReport {
    let dir = std::env::temp_dir().join(format!(
        "foehncraft_radiation_device_{name}_{}",
        std::process::id()
    ));
    let rep = run(case, name, &dir, |_| {}).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    rep
}

/// The case of file `file` with `iterations` outer iterations and the
/// bundles on `device`.
fn example(file: &str, iterations: usize, device: BundleDevice) -> FlowCase {
    let text = std::fs::read_to_string(cases().join(file)).unwrap();
    let mut c = FlowCase::from_toml(&text, &cases()).unwrap();
    c.solver.max_iterations = iterations;
    c.run.threads = Some(2);
    c.radiation.as_mut().unwrap().device = device;
    c
}

fn radiation(r: &FlowReport) -> &RadiationSummary {
    r.solves[0].radiation.as_ref().expect("a radiation summary")
}

/// What a run gave, without its clocks and the book of the device: the
/// iterations, the scalars with their heat balances and the radiation
/// summary, as text (equal text, equal bits).
fn outcome(r: &FlowReport) -> String {
    let mut rad = radiation(r).clone();
    rad.seconds = 0.0;
    rad.share = 0.0;
    rad.device = None;
    format!(
        "{} iterations\n{}\n{}",
        r.solves[0].iterations,
        serde_json::to_string(&r.solves[0].scalars).unwrap(),
        serde_json::to_string(&rad).unwrap()
    )
}

/// Both runs of a case, on the CPU threads and on the device data path:
/// the same bits, and the book of the device.
fn same_on_the_device_path(file: &str, iterations: usize, name: &str) -> RadiationSummary {
    let threads = run_case(&example(file, iterations, BundleDevice::Cpu), name);
    let device = run_case(
        &example(file, iterations, BundleDevice::CpuDevicePath),
        &format!("{name}_device"),
    );
    assert!(radiation(&threads).device.is_none());
    assert!(radiation(&threads).calls >= 2, "{name}: too few calls");
    assert_eq!(outcome(&threads), outcome(&device), "{name}");
    let rad = radiation(&device).clone();
    let d = rad.device.as_ref().expect("the book of the device");
    eprintln!(
        "{name}: {} calls, {} bundles, device {} launches, {:.3} of {:.3} s, {:.1} MB up, \
         {:.1} MB down",
        rad.calls,
        rad.bundles_total,
        d.launches,
        d.seconds,
        rad.seconds,
        d.bytes_up as f64 / 1e6,
        d.bytes_down as f64 / 1e6
    );
    assert_eq!(d.name, "cpu-device-path");
    // every bundle of the run went through the device
    assert_eq!(d.bundles as i64, rad.bundles_total);
    assert!(d.launches >= rad.calls);
    // the bundles are emitted on the device: the records of the emitters
    // go up, far fewer bytes than the records of the bundles (184 each)
    assert!(d.bytes_up > 0 && d.bytes_up < 184 * d.bundles && d.bytes_down > 0);
    assert!(d.seconds > 0.0 && d.seconds <= rad.seconds);
    rad
}

/// A conjugate case with a periodic wrap of the bundles (R1b): transparent
/// gap between two pipes, grey steel walls.
#[test]
fn concentric_pipes_on_the_device_path_are_the_run_on_the_threads() {
    let rad = same_on_the_device_path("cht_concentric_pipes_radiation_periodic.toml", 45, "pipes");
    // a grey gas: one launch per call
    assert_eq!(rad.device.unwrap().launches, rad.calls);
}

/// A WSGG gas (RA2): every grey gas of a call is a launch of its own on the
/// one device of the coupling.
#[test]
fn a_wsgg_gas_on_the_device_path_is_the_run_on_the_threads() {
    let rad = same_on_the_device_path("cht_flue_gas_channel_wsgg.toml", 25, "wsgg");
    let gases = rad.spectral.as_ref().unwrap().gases as u64;
    let launches = rad.device.unwrap().launches;
    assert!(
        launches > rad.calls && launches <= rad.calls * (gases + 1),
        "{launches} launches, {} calls, {gases} grey gases",
        rad.calls
    );
}

/// The reader takes the three devices, writes `device` back only when it
/// is not the default, and refuses another word.
#[test]
fn the_reader_takes_the_device_key() {
    // a Windows checkout has CRLF line ends: the key goes in after a
    // line that ends in LF
    let text =
        std::fs::read_to_string(cases().join("cht_concentric_pipes_radiation_periodic.toml"))
            .unwrap()
            .replace("\r\n", "\n");
    assert!(text.contains("[radiation]\n"));
    let with = |device: &str| {
        text.replacen(
            "[radiation]\n",
            &format!("[radiation]\ndevice = \"{device}\"\n"),
            1,
        )
    };
    let read = |t: &str| FlowCase::from_toml(t, &cases());
    let device = |t: &str| read(t).unwrap().radiation.unwrap().device;
    assert_eq!(device(&text), BundleDevice::Auto);
    assert_eq!(device(&with("auto")), BundleDevice::Auto);
    assert_eq!(device(&with("cpu")), BundleDevice::Cpu);
    assert_eq!(
        device(&with("cpu-device-path")),
        BundleDevice::CpuDevicePath
    );
    assert!(read(&with("gpu")).is_err());
    let echo = |t: &str| toml::to_string(&read(t).unwrap().radiation.unwrap()).unwrap();
    assert!(!echo(&text).contains("device"), "{}", echo(&text));
    assert!(echo(&with("cpu")).contains("device = \"cpu\""));
}
