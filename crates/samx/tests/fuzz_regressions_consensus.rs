//! Inputs that crashed or hung the `consensus_records`, `reference_records` and `depad_records`
//! fuzz targets (`fuzz/regressions/<target>/`), plus their seeds, stay here as permanent tests.

use std::path::Path;

fn each(target: &str, f: fn(&[u8])) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in [format!("regressions/{target}"), format!("seeds/{target}")] {
        for entry in std::fs::read_dir(root.join(dir))
            .into_iter()
            .flatten()
            .flatten()
        {
            f(&std::fs::read(entry.path()).unwrap());
        }
    }
}

#[test]
fn consensus_records() {
    each(
        "consensus_records",
        samx::cmd::consensus::fuzzing::fuzz_consensus,
    );
}

#[test]
fn reference_records() {
    each(
        "reference_records",
        samx::cmd::reference::fuzzing::fuzz_reference,
    );
}

#[test]
fn depad_records() {
    each("depad_records", samx::cmd::depad::fuzzing::fuzz_depad);
}
