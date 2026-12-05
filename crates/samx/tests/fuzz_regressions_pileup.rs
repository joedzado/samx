//! Inputs that crashed or hung the `mpileup_records` and `bedcov_records` fuzz targets
//! (`fuzz/regressions/<target>/`), plus their seeds, stay here as permanent tests.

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
fn mpileup_records() {
    each("mpileup_records", samx::cmd::mpileup::fuzzing::fuzz_mpileup);
}

#[test]
fn bedcov_records() {
    each("bedcov_records", samx::cmd::bedcov::fuzzing::fuzz_bedcov);
}
