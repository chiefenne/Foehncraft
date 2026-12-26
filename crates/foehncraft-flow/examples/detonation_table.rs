//! Writes the ignition-delay table of the detonation model (relief valve
//! plan, stage RV6), `data/detonation-konnov-h2.txt`:
//!
//!   cargo run --release -p foehncraft-flow --example detonation_table

use foehncraft_flow::chemistry::detonation::Induction;

fn main() -> anyhow::Result<()> {
    let name = "konnov-h2";
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/data/detonation-konnov-h2.txt");
    let text = Induction::build(name, None)?.to_text(name);
    std::fs::write(path, text)?;
    println!("{path}");
    Ok(())
}
